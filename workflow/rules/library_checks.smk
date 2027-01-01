# Library checks (library_checks:, inbred mode): RNA of another mouse strain,
# RNA damage, and sex from the reads. Report only: nothing downstream reads
# the tables. They need the BAMs and the coverage of the cohort, not the calls,
# so `snakemake library_checks` scores a run after alignment, before calling.

LIBCHECK = config.get("library_checks") or {}
LIBCHECK_VCF = LIBCHECK.get("vcf") or GENO.get("founder_vcf", "")
LIBCHECK_ANCHOR = LIBCHECK.get("anchor", COMMON)


def library_check_tables():
    """One table per inbred cohort, on the reference its strain is analysed on."""
    if not LIBCHECK.get("enabled", False):
        return []
    if not LIBCHECK_VCF or "://" in LIBCHECK_VCF:
        print("WARNING: library_checks skipped: it needs a local copy of the MGP SNP VCF "
              "(genotypes.founder_vcf or library_checks.vcf).", file=sys.stderr)
        return []
    out = []
    for cohort in sorted({c for _, c in REF_COHORTS if cohort_mode(c) == "inbred"}):
        first = samples.index[samples["cohort"] == cohort][0]
        line = samples.loc[first, "line"]
        if line in LIBCHECK.get("own_strain", {}):
            out.append(f"results/qc/{own_reference(first)}/{cohort}.library_checks.tsv")
        else:
            print(f"WARNING: library_checks skipped for {cohort}: line {line} is not in "
                  "library_checks.own_strain.", file=sys.stderr)
    return out


LIBCHECK_TABLES = library_check_tables()


def libcheck_own(wc):
    return LIBCHECK["own_strain"][samples.loc[cohort_samples(wc.ref, wc.cohort)[0], "line"]]


def print_library_flags():
    """Flagged libraries of every finished table, at the end of a run."""
    for f in LIBCHECK_TABLES:
        if not Path(f).exists():
            continue
        d = pd.read_csv(f, sep="\t", dtype=str).fillna("")
        hit = d[d["flags"] != ""]
        print(f"library_checks: {len(hit)} of {len(d)} libraries flagged in {f}", file=sys.stderr)
        for _, r in hit.head(20).iterrows():
            print(f"  {r['sample']}: {r['flags']} (top strain {r['top_source']} {r['top_frac']}, "
                  f"oxo_excess {r['oxo_excess']}, sex {r['sex']}, from reads {r['sex_reads']})", file=sys.stderr)


rule library_checks:
    """Target for scoring a run after alignment and before calling."""
    input:
        LIBCHECK_TABLES,


rule library_markers:
    input:
        coverage="results/cohort/{ref}/{cohort}/animal_coverage.bed",
        fa="results/refs/{ref}/genome.fa",
        fai="results/refs/{ref}/genome.fa.fai",
        mmi=lambda wc: [] if wc.ref == LIBCHECK_ANCHOR else f"results/refs/{wc.ref}/genome.mmi",
        anchor_fa=f"results/refs/{LIBCHECK_ANCHOR}/genome.fa",
        anchor_fai=f"results/refs/{LIBCHECK_ANCHOR}/genome.fa.fai",
        anchor_mmi=lambda wc: [] if wc.ref == LIBCHECK_ANCHOR else f"results/refs/{LIBCHECK_ANCHOR}/genome.mmi",
    output:
        "results/cohort/{ref}/{cohort}/library_markers.tsv",
    params:
        vcf=LIBCHECK_VCF,
        own=libcheck_own,
        strains=LIBCHECK.get("strains", []),
        anchor=LIBCHECK_ANCHOR,
        is_anchor=lambda wc: wc.ref == LIBCHECK_ANCHOR,
        n_animals=lambda wc: samples.loc[cohort_samples(wc.ref, wc.cohort), "animal"].nunique(),
        min_animal_share=LIBCHECK.get("min_animal_share", 0.5),
        max_markers=LIBCHECK.get("max_markers", 6000),
        flank=config["liftover"]["flank"],
        min_mapq=config["liftover"]["min_mapq"],
    threads: 4
    resources:
        # another assembly needs the whole-genome minimap2 index
        mem_mb=lambda wc, attempt: (16000 if wc.ref == LIBCHECK_ANCHOR else 32000) + 16000 * (attempt - 1),
        runtime=lambda wc, attempt: 720 * attempt,
    log:
        "logs/cohort/{ref}/{cohort}/library_markers.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/library_markers.py"


rule library_check:
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        fa="results/refs/{ref}/genome.fa",
        fai="results/refs/{ref}/genome.fa.fai",
        genes="results/refs/{ref}/genes.bed",
        strandedness="results/qc/{ref}/{sample}.strandedness.tsv",
        markers=lambda wc: f"results/cohort/{wc.ref}/{samples.loc[wc.sample, 'cohort']}/library_markers.tsv",
    output:
        "results/qc/{ref}/{sample}.library_check.json",
    params:
        mapq=config["reads"]["min_mapq"],
        bq=config["reads"]["min_baseq"],
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
        runtime=lambda wc, attempt: 240 * attempt,
    log:
        "logs/qc/{ref}/{sample}.library_check.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/library_check.py"


rule library_checks_summary:
    input:
        libs=lambda wc: expand("results/qc/{{ref}}/{s}.library_check.json", s=cohort_samples(wc.ref, wc.cohort)),
        markers="results/cohort/{ref}/{cohort}/library_markers.tsv",
    output:
        "results/qc/{ref}/{cohort}.library_checks.tsv",
    params:
        own=libcheck_own,
        strains=LIBCHECK.get("strains", []),
        meta=lambda wc: samples.loc[cohort_samples(wc.ref, wc.cohort), ["sample", "animal", "tissue", "sex"]].to_dict("records"),
        max_foreign=LIBCHECK.get("max_foreign", 0.001),
        max_oxo=LIBCHECK.get("max_oxo_excess", 4e-5),
        min_sites=LIBCHECK.get("min_sites", 500),
    resources:
        mem_mb=8000,
        runtime=60,
    log:
        "logs/qc/{ref}/{cohort}.library_checks.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/library_checks_summary.py"
