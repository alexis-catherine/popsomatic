# QTL mapping with r/qtl2 for cohorts with founder haplotypes (bxd, cc, do).
#
# Individuals are samples (animal x tissue) carrying their genome's founder
# allele probabilities (GBRS for CC/DO, BXD genotypes for BXD). Each tissue is
# scanned alone and, when there are several, pooled with tissue as a
# covariate. Covariates: sex, diet, log10 callable bp, and the RNA-SBS1
# (ADAR editing) exposure fraction when RNA-SBS signatures are fit. Primary phenotypes
# (qtl2.primary): log burden, CLR exposures of SBS18 / SBS1 / SBS5 (weighted
# by mutation count) and C>A fraction; everything else is exploratory.
# Outputs per cohort: peaks.tsv (significant after permutation, 1.5-LOD
# intervals, plot files), thresholds.tsv, lod.tsv.gz, inputs.rds (genoprobs,
# map, phenotypes, covariates, kinship: load with readRDS() to run qtl2
# directly) and plots/ (LOD, allele effects, SNP association per peak).

QTL2 = config.get("qtl2", {"enabled": False})
MAP_COHORTS = [c for c in sorted(set(samples["cohort"])) if geno_source(c) != "none"]


def mapping_targets():
    if not QTL2.get("enabled"):
        return []
    return [f"results/qtl2/{c}/peaks.tsv" for c in MAP_COHORTS]


rule founder_snp_table:
    """Founder SNPs as a table (chrom pos ref alt + 0/1 per founder letter)
    for SNP association when no CC variant database is given (BXD always)."""
    input:
        vcf="results/genotypes/founder_snps.vcf.gz",
        csi="results/genotypes/founder_snps.vcf.gz.csi",
    output:
        "results/qtl2/{cohort}/founder_snps.tsv.gz",
    params:
        founders=lambda wc: GENO["founders"][geno_source(wc.cohort)],
    log:
        "logs/qtl2/{cohort}/founder_snps.log",
    conda:
        "../envs/tools.yaml"
    script:
        "../scripts/founder_snp_table.py"


rule qtl2_map:
    input:
        samples="results/samples.resolved.tsv",
        burden=lambda wc: f"results/calls/{COMMON}/{wc.cohort}.burden.tsv",
        sbs96=lambda wc: f"results/calls/{COMMON}/{wc.cohort}.sbs96.tsv",
        exposures=(f"results/signatures/{POOLS[0]}/exposures.tsv"
                   if SIG.get("enabled") and POOLS else []),
        rna_sbs=("results/signatures/rna_sbs_exposures.tsv"
                 if SIG.get("enabled") and SIG.get("rna_sbs") else []),
        alleleprobs="results/genotypes/{cohort}/alleleprobs.tsv.gz",
        founder_snps="results/qtl2/{cohort}/founder_snps.tsv.gz",
        genes=f"results/refs/{COMMON}/genes.bed",
        exclude_samples=EXCLUDE_FILE,
    output:
        peaks="results/qtl2/{cohort}/peaks.tsv",
        thresholds="results/qtl2/{cohort}/thresholds.tsv",
        lod="results/qtl2/{cohort}/lod.tsv.gz",
        inputs="results/qtl2/{cohort}/inputs.rds",
        plots=directory("results/qtl2/{cohort}/plots"),
        notes="results/qtl2/{cohort}/notes.txt",
    params:
        cohort=lambda wc: wc.cohort,
        excluded=EXCLUDED,
        n_perm=QTL2.get("n_perm", 1000),
        alpha=QTL2.get("alpha", 0.05),
        drop=QTL2.get("drop", 1.5),
        primary=QTL2.get("primary", ["log_burden"]),
        min_individuals=QTL2.get("min_individuals", 10),
        burden_caller=QTL2.get("burden_caller", "primary"),
        sex_interaction=QTL2.get("sex_interaction", True),
        age_interaction=QTL2.get("age_interaction", False),
        n_perm_int=QTL2.get("n_perm_interaction", QTL2.get("n_perm", 1000)),
        min_per_stratum=QTL2.get("min_per_stratum", 5),
        cc_variants=QTL2.get("cc_variants", "") or "",
        mgi_genes=QTL2.get("mgi_genes", "") or "",
    # scans run in parallel over the threads (qtl2 cores); an 8-founder grid
    # with 1,000 permutations per model takes ~8 h per phenotype single-threaded
    threads: 8
    resources:
        mem_mb=64000,
        runtime=2880,
    log:
        "logs/qtl2/{cohort}/map.log",
    conda:
        "../envs/r_qtl2.yaml"
    script:
        "../scripts/qtl2_map.R"
