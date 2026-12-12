# Shearwater-style beta-binomial caller (Gerstung et al. 2014), in R.
# Each sample is tested against the pooled counts of the other animals in its
# cohort (never other tissues of the same animal), strand by strand; a call
# needs both strands (max p-value) and BH FDR < shearwater.fdr.


rule shearwater:
    input:
        counts="results/cohort/{ref}/{cohort}/counts.tsv.gz",
        samples="results/samples.resolved.tsv",
    output:
        "results/cohort/{ref}/{cohort}/shearwater.tsv.gz",
    params:
        rho=config["shearwater"]["rho"],
        pseudocount=config["shearwater"]["pseudocount"],
        fdr=config["shearwater"]["fdr"],
        min_alt=config["shearwater"]["min_alt_reads"],
    resources:
        mem_mb=16000,
        runtime=240,
    log:
        "logs/cohort/{ref}/{cohort}/shearwater.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/shearwater.R"
