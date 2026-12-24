# Mutational signatures with SigProfiler.
#
# PASS calls outside the editing-confounded class form SBS96 catalogs per
# sample (results/calls/*.sbs96.tsv, with each sample's trinucleotide
# opportunity). Catalogs are rescaled from callable-territory context to the
# genome context that COSMIC signatures assume, pooled by each pool_by
# grouping (line, tissue, ...) for de novo extraction, then every sample is
# fit with the de novo signatures decomposed into COSMIC (signatures.genome,
# mm39 by default) plus, when given, the COSMIC RNA-SBS signatures folded to
# 96 channels as nuisance signatures, so editing and RNA-level artefacts are
# absorbed instead of leaking into SBS fits.
# RNA-SBS exposures are also fit on 192-channel, strand-resolved catalogs and
# reported as QC; RNA-SBS1 (ADAR) is a fourth editing estimate. They are
# never mapped as traits.

SIG = config.get("signatures", {"enabled": False})
PRIMARY_ARMS = sorted({(own_reference(s), samples.loc[s, "cohort"]) for s in samples.index})
POOLS = list(SIG.get("pool_by", []))


def pool_columns(pool):
    return pool.split("_") if pool == "line_tissue" else [pool]


def signature_targets():
    if not SIG.get("enabled"):
        return []
    t = [f"results/signatures/{p}/exposures.tsv" for p in POOLS]
    t += [f"results/signatures/{p}/signature_qc.tsv" for p in POOLS]
    if SIG.get("rna_sbs"):
        t.append("results/signatures/rna_sbs_exposures.tsv")
    return t


rule genome_trinuc:
    input:
        fa=f"results/refs/{COMMON}/genome.fa",
        fai=f"results/refs/{COMMON}/genome.fa.fai",
    output:
        "results/signatures/genome_trinuc.tsv",
    params:
        window=SIG.get("genome_trinuc", {}).get("window", 100000),
        n_windows=SIG.get("genome_trinuc", {}).get("n_windows", 2000),
        contigs_regex=config["contigs_regex"],
    log:
        "logs/signatures/genome_trinuc.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/genome_trinuc.py"


rule signature_matrices:
    input:
        samples="results/samples.resolved.tsv",
        sbs96=[f"results/calls/{r}/{c}.sbs96.tsv" for r, c in PRIMARY_ARMS],
        genome_trinuc="results/signatures/genome_trinuc.tsv",
        exclude_samples=EXCLUDE_FILE,
    output:
        pooled="results/signatures/{pool}/pooled_sbs96.tsv",
        per_sample="results/signatures/{pool}/samples_sbs96.tsv",
    params:
        pool_by=lambda wc: pool_columns(wc.pool),
        excluded=EXCLUDED,
        strand_corrected=bool(SIG.get("strand_corrected", False)),
    wildcard_constraints:
        pool="|".join(POOLS) or "NO_POOL",
    log:
        "logs/signatures/{pool}/matrices.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/signature_matrices.R"


rule signature_database:
    """COSMIC SBS for signatures.genome plus RNA-SBS folded to 96 channels."""
    input:
        rna=SIG.get("rna_sbs") or [],
    output:
        "results/signatures/signature_database.tsv",
    params:
        genome=SIG.get("genome", "mm39"),
        cosmic_version=SIG.get("cosmic_version", 3.4),
    log:
        "logs/signatures/database.log",
    conda:
        "../envs/sigprofiler.yaml"
    script:
        "../scripts/signature_database.py"


rule sigprofiler_extract:
    input:
        matrix="results/signatures/{pool}/pooled_sbs96.tsv",
    output:
        signatures="results/signatures/{pool}/denovo_signatures.tsv",
    params:
        step="extract",
        outdir=lambda wc: f"results/signatures/{wc.pool}/extractor",
        genome=SIG.get("genome", "mm39"),
        min_sigs=SIG.get("min_signatures", 1),
        max_sigs=SIG.get("max_signatures", 8),
        nmf_replicates=SIG.get("nmf_replicates", 100),
    threads: 16
    resources:
        mem_mb=32000,
        runtime=1440,
    log:
        "logs/signatures/{pool}/extract.log",
    conda:
        "../envs/sigprofiler.yaml"
    script:
        "../scripts/sigprofiler.py"


rule sigprofiler_assign:
    input:
        matrix="results/signatures/{pool}/samples_sbs96.tsv",
        signatures="results/signatures/{pool}/denovo_signatures.tsv",
        database="results/signatures/signature_database.tsv",
    output:
        activities="results/signatures/{pool}/activities.tsv",
    params:
        step="assign",
        outdir=lambda wc: f"results/signatures/{wc.pool}/assignment",
        genome=SIG.get("genome", "mm39"),
        cosmic_version=SIG.get("cosmic_version", 3.4),
    threads: 8
    resources:
        mem_mb=16000,
        runtime=480,
    log:
        "logs/signatures/{pool}/assign.log",
    conda:
        "../envs/sigprofiler.yaml"
    script:
        "../scripts/sigprofiler.py"


rule signature_qc:
    input:
        signatures="results/signatures/{pool}/denovo_signatures.tsv",
        activities="results/signatures/{pool}/activities.tsv",
        database="results/signatures/signature_database.tsv",
    output:
        qc="results/signatures/{pool}/signature_qc.tsv",
        exposures="results/signatures/{pool}/exposures.tsv",
    log:
        "logs/signatures/{pool}/qc.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/signature_qc.R"


rule rna_sbs_fit:
    """RNA-SBS exposures on strand-resolved 192-channel catalogs (QC)."""
    input:
        calls=[f"results/calls/{r}/{c}.calls.tsv.gz" for r, c in PRIMARY_ARMS],
        rna=SIG.get("rna_sbs") or [],
        database="results/signatures/signature_database.tsv",
        exclude_samples=EXCLUDE_FILE,
    output:
        "results/signatures/rna_sbs_exposures.tsv",
    params:
        excluded=EXCLUDED,
        sig_caller=SIG_CALLER,
        background=SIG.get("rna_background", ["SBS1", "SBS5"]),
    log:
        "logs/signatures/rna_sbs.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/rna_sbs_fit.R"
