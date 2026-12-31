# Functional annotation of the calls with SnpEff, and an optional dN/dS
# selection test with dndscv. Both use the reference the calls are in: the
# own-strain assembly in inbred mode, the common reference (GRCm39) for
# bxd/cc/do, whose calls are reported on GRCm39 coordinates.

ANNOT = config.get("annotation", {}) or {}
SNPEFF = ANNOT.get("snpeff", {}) or {}
DNDS = ANNOT.get("dndscv", {}) or {}
PARENT_REF = ANNOT.get("parent_reference") or COMMON


def annotation_targets():
    t = []
    if SNPEFF.get("enabled", True):
        for ref, cohort in REF_COHORTS:
            t += [f"results/calls/{ref}/{cohort}.annotated.tsv.gz",
                  f"results/calls/{ref}/{cohort}.impact.tsv"]
    if DNDS.get("enabled", False):
        for ref, cohort in REF_COHORTS:
            t.append(f"results/dndscv/{ref}/{cohort}.global.tsv")
    return t


def parent_gtf(wc):
    # GRCm39 annotation that projection_parent_transcript IDs refer to.
    if PARENT_REF in config["references"] and PARENT_REF != wc.ref:
        return f"results/refs/{PARENT_REF}/annotation.gtf"
    return []


rule snpeff_db:
    """SnpEff database built from this reference's own FASTA and GTF."""
    input:
        fa="results/refs/{ref}/genome.fa",
        gtf="results/refs/{ref}/annotation.gtf",
    output:
        directory("results/snpeff/{ref}"),
    params:
        scripts=SCRIPTS,
    threads: 1
    resources:
        mem_mb=SNPEFF.get("mem_mb", 16000),
        runtime=240,
    log:
        "logs/snpeff/{ref}.build.log",
    conda:
        "../envs/snpeff.yaml"
    shell:
        "bash {params.scripts}/snpeff_build.sh {wildcards.ref} {input.fa} {input.gtf} "
        "{output} {resources.mem_mb} > {log} 2>&1"


rule annotate_calls:
    """Most severe SnpEff effect per call, with gene and GRCm39 parent IDs,
    and per-sample counts by impact and effect class."""
    input:
        calls="results/calls/{ref}/{cohort}.calls.tsv.gz",
        db="results/snpeff/{ref}",
        gtf="results/refs/{ref}/annotation.gtf",
        parent_gtf=parent_gtf,
    output:
        annotated="results/calls/{ref}/{cohort}.annotated.tsv.gz",
        impact="results/calls/{ref}/{cohort}.impact.tsv",
    params:
        ref=lambda wc: wc.ref,
        ud=SNPEFF.get("upstream_downstream", 0),
        samples=lambda wc: cohort_samples(wc.ref, wc.cohort),
    resources:
        mem_mb=lambda wc, attempt: SNPEFF.get("mem_mb", 16000) * attempt,
        runtime=lambda wc, attempt: 120 * attempt,
    log:
        "logs/snpeff/{ref}/{cohort}.ann.log",
    conda:
        "../envs/snpeff.yaml"
    script:
        "../scripts/annotate_calls.py"


rule dndscv_cds:
    input:
        gtf="results/refs/{ref}/annotation.gtf",
    output:
        "results/dndscv/{ref}/cds.tsv",
    params:
        contigs_regex=config["contigs_regex"],
    log:
        "logs/dndscv/{ref}.cds.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/dndscv_cds.py"


rule dndscv_ref:
    input:
        cds="results/dndscv/{ref}/cds.tsv",
        fa="results/refs/{ref}/genome.fa",
        fai="results/refs/{ref}/genome.fa.fai",
    output:
        "results/dndscv/{ref}/refcds.rda",
    resources:
        mem_mb=DNDS.get("mem_mb", 24000),
        runtime=480,
    log:
        "logs/dndscv/{ref}.buildref.log",
    conda:
        "../envs/dndscv.yaml"
    script:
        "../scripts/dndscv_buildref.R"


rule dndscv:
    """Global and per-gene dN/dS of the PASS calls outside the editing class."""
    input:
        calls="results/calls/{ref}/{cohort}.calls.tsv.gz",
        refdb="results/dndscv/{ref}/refcds.rda",
        exclude_samples=EXCLUDE_FILE,
    output:
        global_="results/dndscv/{ref}/{cohort}.global.tsv",
        genes="results/dndscv/{ref}/{cohort}.genes.tsv",
    params:
        excluded=EXCLUDED,
        caller=DNDS.get("caller", "primary"),
        min_mutations=DNDS.get("min_mutations", 50),
        max_per_gene=DNDS.get("max_muts_per_gene_per_sample", 3),
        max_per_sample=DNDS.get("max_coding_muts_per_sample", 3000),
    resources:
        mem_mb=DNDS.get("mem_mb", 24000),
        runtime=240,
    log:
        "logs/dndscv/{ref}/{cohort}.log",
    conda:
        "../envs/dndscv.yaml"
    script:
        "../scripts/dndscv_run.R"
