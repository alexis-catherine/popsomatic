# Recurrence panel of normals. A site-allele is in the panel when it has
# >= pon.min_alt_reads alt reads in >= pon_min_animals distinct animals of
# the cohort (read evidence, not PASS calls). The cohort is set by the mode:
#   inbred      -> animals of the same strain (within-strain normal)
#   bxd, cc, do -> all animals of the population (germline alleles recur
#                  across lines or animals that share a founder haplotype)
# The same table drives the final recurrence filter, so Mutect2 and the
# beta-binomial caller are filtered identically.


rule recurrence_pon:
    input:
        counts="results/cohort/{ref}/{cohort}/counts.tsv.gz",
        samples="results/samples.resolved.tsv",
        fai="results/refs/{ref}/genome.fa.fai",
    output:
        table="results/cohort/{ref}/{cohort}/recurrence.tsv.gz",
        vcf=temp("results/cohort/{ref}/{cohort}/pon.vcf"),
    params:
        min_alt=config["pon"]["min_alt_reads"],
        min_vaf=config["pon"]["min_vaf"],
        min_animals=lambda wc: config["modes"][cohort_mode(wc.cohort)]["pon_min_animals"],
    # recurrence_pon.R reads the count matrix one genomic bin at a time, so
    # memory no longer grows with the cohort; time does (about 10 us per
    # sample x site row).
    resources:
        mem_mb=lambda wc, attempt: 16000 * attempt,
        runtime=lambda wc, attempt: 1440 * attempt,
    log:
        "logs/cohort/{ref}/{cohort}/recurrence.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/recurrence_pon.R"


rule bgzip_pon:
    input:
        "results/cohort/{ref}/{cohort}/pon.vcf",
    output:
        vcf="results/cohort/{ref}/{cohort}/pon.vcf.gz",
        tbi="results/cohort/{ref}/{cohort}/pon.vcf.gz.tbi",
    log:
        "logs/cohort/{ref}/{cohort}/pon_bgzip.log",
    conda:
        "../envs/tools.yaml"
    shell:
        "(bgzip -c {input} > {output.vcf} && tabix -p vcf {output.vcf}) 2> {log}"
