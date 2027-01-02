import re
import sys
from pathlib import Path

import pandas as pd
from snakemake.utils import validate

SAFE = r"[A-Za-z0-9_.\-]+"
MODES = ("inbred", "bxd", "cc", "do")
SCRIPTS = str(Path(workflow.basedir) / "scripts")

validate(config, "../../config/schemas/config.schema.yaml")


def _read_sheet(path):
    df = pd.read_csv(path, sep="\t", dtype=str, comment="#").fillna("")
    df.columns = [c.strip() for c in df.columns]
    return df


samples = _read_sheet(config["samples"])
units = _read_sheet(config["units"])
if samples.empty:
    raise WorkflowError(f"No samples in {config['samples']}.")
for col in ("sex", "diet", "population", "germline_vcf"):
    if col not in samples.columns:
        samples[col] = ""
for col in ("srr", "fq1", "fq2"):
    if col not in units.columns:
        units[col] = ""
validate(samples, "../../config/schemas/samples.schema.yaml")
validate(units, "../../config/schemas/units.schema.yaml")

if samples["sample"].duplicated().any():
    dups = samples.loc[samples["sample"].duplicated(), "sample"].tolist()
    raise WorkflowError(f"Duplicate sample IDs: {dups}")
samples = samples.set_index("sample", drop=False)
if units.duplicated(["sample", "unit"]).any():
    dups = units.loc[units.duplicated(["sample", "unit"]), ["sample", "unit"]].values.tolist()
    raise WorkflowError(f"Duplicate (sample, unit) rows in units sheet: {dups}")
units = units.set_index(["sample", "unit"], drop=False)
missing = set(samples.index) - set(units["sample"])
if missing:
    raise WorkflowError(f"Samples without units: {sorted(missing)}")
extra = set(units["sample"]) - set(samples.index)
if extra:
    raise WorkflowError(f"Units for unknown samples: {sorted(extra)}")

# Libraries left out of the pooled analyses (exclude_samples:). They stay in
# the sheets, so alignment, panels of normals and calling do not change. The
# file is an input of the rules that apply it, so editing it reruns only them.
EXCLUDE_FILE = config.get("exclude_samples") or []
EXCLUDED = []
if EXCLUDE_FILE:
    _ex = _read_sheet(EXCLUDE_FILE)
    if "sample" not in _ex.columns:
        raise WorkflowError(f"{EXCLUDE_FILE} needs a 'sample' column.")
    EXCLUDED = sorted(set(_ex["sample"]))
    unknown = set(EXCLUDED) - set(samples.index)
    if unknown:
        raise WorkflowError(f"exclude_samples: not in the sample sheet: {sorted(unknown)}")


# ---------------------------------------------------------------------------
# Population modes: reference and cohort for every sample
# ---------------------------------------------------------------------------
def mode_cfg(sample):
    return config["modes"][samples.loc[sample, "mode"]]


COMMON = config["common_reference"]["name"]
USE_COMMON = bool(config["common_reference"]["enabled"])


def own_reference(sample):
    row = samples.loc[sample]
    if mode_cfg(sample)["reference"] == "own":
        ref = config.get("line_reference", {}).get(row["line"])
        if ref is None:
            raise WorkflowError(
                f"Sample {sample}: line '{row['line']}' is in mode '{row['mode']}' "
                "(own-strain reference) but has no entry in line_reference."
            )
        return ref
    return COMMON


def references_for(sample):
    refs = [own_reference(sample)]
    if USE_COMMON and COMMON not in refs:
        refs.append(COMMON)
    for r in refs:
        if r not in config["references"]:
            raise WorkflowError(f"Reference '{r}' (sample {sample}) is not in config references.")
    return refs


def cohort_of(sample):
    """Cohort = the set of samples that form the panel of normals and the
    beta-binomial background. Named <mode>-<line> or <mode>-<population>."""
    row = samples.loc[sample]
    if mode_cfg(sample)["cohort"] == "line":
        key = row["line"]
    else:
        key = row["population"] or row["mode"]
    return f"{row['mode']}-{key}"


samples["cohort"] = [cohort_of(s) for s in samples.index]
samples["refs"] = [",".join(references_for(s)) for s in samples.index]

# A cohort must not mix modes (the cohort name carries the mode, so it can't).
REF_COHORTS = sorted(
    {(r, c) for s, c in zip(samples.index, samples["cohort"]) for r in references_for(s)}
)
USED_REFS = sorted({r for r, _ in REF_COHORTS})


# Sample lists by cohort and by genome. Input functions call these once per
# job, so scanning the sheet with samples.loc each time made planning
# quadratic in the number of samples (DO, 376 libraries: over 25 minutes
# to build the DAG). Built once from the finished sheet instead.
_COHORT_SAMPLES = {}
for _s, _c, _r in zip(samples.index, samples["cohort"], samples["refs"]):
    for _ref in _r.split(","):
        _COHORT_SAMPLES.setdefault((_ref, _c), []).append(_s)


def cohort_samples(ref, cohort):
    return list(_COHORT_SAMPLES.get((ref, cohort), []))


def geno_source(cohort):
    """Where founder haplotypes come from for a cohort: gbrs | bxd_geno | none."""
    return config["modes"][cohort_mode(cohort)].get("genotypes", "none")


def genome_of(sample):
    """Genome a sample comes from, for haplotype-based references and the
    known-germline filter: the line for BXD and CC (inbred lines), the animal
    for DO. Empty when the cohort has no genotype source."""
    row = samples.loc[sample]
    if geno_source(row["cohort"]) == "none":
        return ""
    return row["animal"] if row["mode"] == "do" else row["line"]


def genome_cohort(gid):
    try:
        return _GENOME_COHORT[gid]
    except KeyError:
        raise WorkflowError(f"Unknown genome id {gid}")


def align_ref(sample, ref):
    """Genome a sample's reads are aligned to for a reporting reference. Same
    as `ref` except in modes with `reference: pseudo`, where reads go to the
    sample's SNV pseudo-reference (same coordinates as the common reference,
    so everything after alignment is reported on the common reference)."""
    gid = samples.loc[sample, "genome"]
    if ref == COMMON and mode_cfg(sample)["reference"] == "pseudo" and gid:
        return f"pseudo_{gid}"
    return ref


def call_fa(sample, ref):
    """FASTA a sample is aligned to, piled up and called against. In pseudo
    modes it is the sample's own SNV pseudo-reference, so the genome's
    homozygous germline SNVs are reference bases (not Mutect2 candidates that
    distort its clustered-event and haplotype filters) and every REF base is
    the genome's own. Coordinates equal the common reference."""
    a = align_ref(sample, ref)
    if a.startswith("pseudo_"):
        return f"results/pseudo/{a[len('pseudo_'):]}/genome.fa"
    return f"results/refs/{a}/genome.fa"


def calling_fa(sample, ref):
    """FASTA Mutect2 calls against. In pseudo modes with
    genotypes.rna_homalt.enabled, the pseudo-reference plus the genome's
    RNA-derived hom-alt sites (genotypes.smk calling_fasta); otherwise
    call_fa. Coordinates are the same; discovery pileups keep call_fa, so
    the extra sites can be found from them without a cycle."""
    fa = call_fa(sample, ref)
    rh = (config.get("genotypes", {}) or {}).get("rna_homalt", {}) or {}
    if fa.startswith("results/pseudo/") and rh.get("enabled", True):
        return fa[: -len("genome.fa")] + "calling.fa"
    return fa


def calling_fai(sample, ref):
    return calling_fa(sample, ref) + ".fai"


def calling_dict(sample, ref):
    return calling_fa(sample, ref)[: -len(".fa")] + ".dict"


def genome_samples(gid):
    return list(_GENOME_SAMPLES.get(gid, []))


def ig_loci(ref):
    """BED of the whole antibody loci, removed from calls and callable bases."""
    return [f"results/refs/{ref}/ig_loci.bed"] if config.get("exclude_ig_loci", True) else []


def genome_masks(sample):
    """BEDs removed from a sample's callable bases: breakpoint gaps + founder
    indels, and RNA hom-alt sites (both only for founder-built genomes)."""
    gid = samples.loc[sample, "genome"]
    if not gid:
        return []
    out = [f"results/genotypes/genomes/{gid}.mask.bed"]
    rh = (config.get("genotypes", {}) or {}).get("rna_homalt", {}) or {}
    if rh.get("enabled", True) and call_fa(sample, COMMON).startswith("results/pseudo/"):
        out.append(f"results/genotypes/genomes/{gid}.rna_homalt.bed")
    return out


def call_fai(sample, ref):
    return call_fa(sample, ref) + ".fai"


def call_dict(sample, ref):
    return call_fa(sample, ref)[: -len(".fa")] + ".dict"


def star_index_for(sample, ref):
    a = align_ref(sample, ref)
    if a.startswith("pseudo_"):
        return f"results/pseudo/{a[len('pseudo_'):]}/star_index"
    return f"results/refs/{a}/star_index"


def cohort_mode(cohort):
    return cohort.split("-", 1)[0]


samples["genome"] = [genome_of(s) for s in samples.index]
_GENOME_SAMPLES, _GENOME_COHORT = {}, {}
for _s, _g, _c in zip(samples.index, samples["genome"], samples["cohort"]):
    if _g:
        _GENOME_SAMPLES.setdefault(_g, []).append(_s)
        _GENOME_COHORT.setdefault(_g, _c)
for _s in samples.index:
    if mode_cfg(_s)["reference"] == "pseudo" and not samples.loc[_s, "genome"]:
        raise WorkflowError(
            f"Sample {_s}: mode '{samples.loc[_s, 'mode']}' uses reference: pseudo but has "
            "genotypes: none; set modes.<mode>.genotypes or use reference: common."
        )
GENOMES = sorted({g for g in samples["genome"] if g})


# ---------------------------------------------------------------------------
# Design checks (warnings and hard errors that depend on the mode)
# ---------------------------------------------------------------------------
def _design_checks():
    for (ref, cohort) in REF_COHORTS:
        ss = cohort_samples(ref, cohort)
        mode = cohort_mode(cohort)
        mcfg = config["modes"][mode]
        animals = samples.loc[ss, "animal"].unique()
        if len(animals) < mcfg["pon_min_animals"] + 1:
            print(
                f"WARNING: cohort {cohort} on {ref} has {len(animals)} animals; the recurrence "
                f"panel of normals needs > {mcfg['pon_min_animals']} to be informative.",
                file=sys.stderr,
            )
        k = int(config["pon"]["min_covered_animals"])
        if len(animals) < k + 1:
            print(
                f"WARNING: cohort {cohort} on {ref} has {len(animals)} animals, but a base is "
                f"callable only where >= {k} OTHER animals are covered (pon.min_covered_animals). "
                "No base can qualify, so this cohort will have no callable bases and no calls. "
                f"Lower pon.min_covered_animals to at most {max(len(animals) - 1, 0)} to analyse it "
                "(0 turns the coverage check off).",
                file=sys.stderr,
            )
        tissues_per_animal = samples.loc[ss].groupby("animal")["tissue"].nunique()
        few = tissues_per_animal[tissues_per_animal < mcfg["min_tissues"]]
        if len(few):
            raise WorkflowError(
                f"Mode '{mode}' needs >= {mcfg['min_tissues']} tissues per animal "
                f"(the other tissues are the normal). Too few for: {list(few.index)}"
            )
        if mode in ("bxd", "cc"):
            per_line = samples.loc[ss].groupby("line")["animal"].nunique()
            singles = per_line[per_line < 2]
            if len(singles):
                print(
                    f"NOTE: {len(singles)} {mode} line(s) in {cohort} have one animal; their "
                    "line-private germline variants are only caught by max_vaf and by "
                    "cross-tissue evidence. Calls are tagged line_singleton.",
                    file=sys.stderr,
                )


_design_checks()


# ---------------------------------------------------------------------------
# Units and FASTQs
# ---------------------------------------------------------------------------
def sample_fastqs(sample):
    """All FASTQs of a sample, R1 files first then R2 (paired) or R1 only."""
    from types import SimpleNamespace
    fq = [fastqs(SimpleNamespace(sample=sample, unit=u)) for u in sample_units(sample)]
    return [f[0] for f in fq] + [f[1] for f in fq if len(f) > 1]


def germline_sites_input(ref, cohort):
    """Known germline sites of the cohort's genomes (haplotype-based); only
    on the common reference, which the founder SNPs are on."""
    if ref == COMMON and geno_source(cohort) != "none":
        return f"results/genotypes/{cohort}/germline_sites.tsv.gz"
    return []


def sample_units(sample):
    return units.loc[sample, "unit"].tolist() if sample in units["sample"].values else []


def unit_row(sample, unit):
    return units.loc[(sample, unit)]


def library_layout(sample):
    """PE, SE or mixed, from the units sheet. Only a fallback: the two-strand
    tests read the layout measured from the BAM (strandedness paired_frac)."""
    lays = {unit_row(sample, u)["layout"] for u in sample_units(sample)}
    return lays.pop() if len(lays) == 1 else ("mixed" if lays else "PE")


def cohort_layout(ref, cohort):
    return {s: library_layout(s) for s in cohort_samples(ref, cohort)}


def fastqs(wildcards):
    u = unit_row(wildcards.sample, wildcards.unit)
    if u["srr"]:
        base = f"results/fastq/{wildcards.sample}/{wildcards.unit}"
        if u["layout"] == "PE":
            return [f"{base}_R1.fastq.gz", f"{base}_R2.fastq.gz"]
        return [f"{base}_R1.fastq.gz"]
    if u["layout"] == "PE":
        return [u["fq1"], u["fq2"]]
    return [u["fq1"]]


def germline_vcf(sample):
    return samples.loc[sample, "germline_vcf"]


# ---------------------------------------------------------------------------
# Scatter chunks
# ---------------------------------------------------------------------------
# Germline-VAF test (filters.germline_vaf_test, filters.het_test): see
# R/popsomatic.R het_fit_table and README "Germline-het test".
# modes.<mode>.germline_vaf_test overrides filters.germline_vaf_test.
GERMLINE_VAF_TEST = (config.get("filters") or {}).get("germline_vaf_test", "cap")


def vaf_test(mode):
    return (config["modes"].get(mode) or {}).get("germline_vaf_test") or GERMLINE_VAF_TEST


HET_TEST = {
    "alpha": 0.01, "min_fit_sites": 200, "min_fit_depth": 20, "default_mu": 0.5,
    "default_rho": 0.05, "mu": None, "rho": None, "max_fit_positions": 200000,
    **((config.get("filters") or {}).get("het_test") or {}),
}

# Primary call set (primary_set:): the caller set and flags the burden,
# spectrum, signature, spike-in, qtl2 and dndscv outputs use by default.
# See R/popsomatic.R primary_cfg.
PRIMARY = {
    "caller": "mutect2", "exclude": ["c2u_class", "apobec1_like", "known_c2u"],
    "exclude_tx": ["A>T"], "min_vaf": 0.07, "homopolymer_run": 5,
    "min_site_tissues": 1,
    **(config.get("primary_set") or {}),
}
# shearwater.enabled: false drops the beta-binomial caller (Mutect2 only)
SW_ON = bool(config["shearwater"].get("enabled", True))
if not SW_ON and PRIMARY["caller"] in ("both", "shearwater"):
    raise WorkflowError(
        f"primary_set.caller is {PRIMARY['caller']!r} but shearwater.enabled is false."
    )


# signatures.call_set: the calls in SBS96 catalogs (primary by default);
# replaces signatures.callers, a list of per-call caller labels
_SIG_CFG = config.get("signatures") or {}
SIG_SET = _SIG_CFG.get("call_set") or "primary"
if "callers" in _SIG_CFG and "call_set" not in _SIG_CFG:
    print(
        "popsomatic: signatures.callers is replaced by signatures.call_set; "
        f"using call_set {SIG_SET!r}",
        file=sys.stderr,
    )
# caller set for the RNA-SBS QC fit (editing class kept): the primary set's
# caller when call_set is primary
SIG_CALLER = PRIMARY["caller"] if SIG_SET == "primary" else SIG_SET


def shearwater_table(ref, cohort):
    """The cohort's Shearwater calls, or [] when shearwater.enabled is false."""
    return f"results/cohort/{ref}/{cohort}/shearwater.tsv.gz" if SW_ON else []


CHUNKS = [f"{i:04d}" for i in range(int(config["scatter_count"]))]


# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------
def concordance_cohorts():
    """Cohorts whose own reference differs from the common one."""
    out = []
    if not USE_COMMON:
        return out
    for cohort in sorted(set(samples["cohort"])):
        ss = samples.index[samples["cohort"] == cohort]
        owns = {own_reference(s) for s in ss}
        for own in owns:
            if own != COMMON:
                out.append((own, cohort))
    return out


def final_targets():
    t = ["results/manifest.tsv"]
    for ref, cohort in REF_COHORTS:
        t += [
            f"results/calls/{ref}/{cohort}.calls.tsv.gz",
            f"results/calls/{ref}/{cohort}.burden.tsv",
            f"results/calls/{ref}/{cohort}.spectrum.tsv",
            f"results/calls/{ref}/{cohort}.spectrum_rates.tsv",
            f"results/calls/{ref}/{cohort}.editing.tsv",
            f"results/editing/{ref}/{cohort}.apobec1.tsv",
        ]
    for own, cohort in concordance_cohorts():
        t.append(f"results/concordance/{own}/{cohort}.tsv")
    return t


def ref_src(ref, key):
    return config["references"][ref].get(key, "") or ""


def own_refs_in_use():
    return sorted({own_reference(s) for s in samples.index})
