# Candidate sites and the joint allele-count matrix for each cohort.
#  1. per sample: positions in its callable territory with >= N alt reads
#  2. per cohort: union of those positions
#  3. per cohort and chunk: AD/ADF/ADR for every cohort sample at every
#     union site ("force-calling" by read counts, not by PASS status). This
#     matrix feeds the recurrence panel of normals, the cross-tissue filter
#     and the beta-binomial caller.

MPILEUP = (
    f"-q {config['reads']['min_mapq']} -Q {config['reads']['min_baseq']} "
    "-B -I -d 1000000 -a AD,ADF,ADR"
)


rule sample_candidates:
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        callable="results/callable/{ref}/{sample}.raw.bed",
        fa=lambda wc: call_fa(wc.sample, wc.ref),
        fai=lambda wc: call_fai(wc.sample, wc.ref),
    output:
        "results/candidates/{ref}/{sample}.sites.tsv.gz",
    params:
        mpileup=MPILEUP,
        min_alt=config["candidates"]["min_alt_reads"],
    resources:
        mem_mb=4000,
        runtime=480,
    log:
        "logs/candidates/{ref}/{sample}.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        if [ ! -s {input.callable} ]; then : | gzip > {output}; exit 0; fi
        bcftools mpileup -f {input.fa} -R {input.callable} {params.mpileup} -Ou {input.bam} 2> {log} \
          | bcftools view -i 'SUM(FMT/AD[0:1-])>={params.min_alt}' -Ou 2>> {log} \
          | bcftools query -f '%CHROM\\t%POS\\n' 2>> {log} | gzip > {output}
        """


rule cohort_sites:
    input:
        lambda wc: expand(
            "results/candidates/{{ref}}/{sample}.sites.tsv.gz", sample=cohort_samples(wc.ref, wc.cohort)
        ),
    output:
        "results/cohort/{ref}/{cohort}/sites.tsv",
    resources:
        mem_mb=8000,
    log:
        "logs/cohort/{ref}/{cohort}/sites.log",
    conda:
        "../envs/tools.yaml"
    shell:
        "(zcat {input} | sort -k1,1 -k2,2n -u -T {resources.tmpdir} > {output}) 2> {log}"


def pileup_groups(ref, cohort):
    """Cohort BAMs grouped by the FASTA they are called against."""
    groups = {}
    for s in cohort_samples(ref, cohort):
        groups.setdefault(call_fa(s, ref), []).append(f"results/bam/{ref}/{s}.bam")
    return dict(sorted(groups.items()))


rule cohort_counts_chunk:
    input:
        bams=lambda wc: expand("results/bam/{{ref}}/{sample}.bam", sample=cohort_samples(wc.ref, wc.cohort)),
        bais=lambda wc: expand(
            "results/bam/{{ref}}/{sample}.bam.bai", sample=cohort_samples(wc.ref, wc.cohort)
        ),
        sites="results/cohort/{ref}/{cohort}/sites.tsv",
        chunk="results/refs/{ref}/chunks/{chunk}.bed",
        fa=lambda wc: sorted({call_fa(s, wc.ref) for s in cohort_samples(wc.ref, wc.cohort)}),
        fai=lambda wc: sorted({call_fai(s, wc.ref) for s in cohort_samples(wc.ref, wc.cohort)}),
    output:
        temp("results/cohort/{ref}/{cohort}/counts/{chunk}.tsv.gz"),
    params:
        mpileup=MPILEUP,
        groups=lambda wc: " ".join(
            f"{fa}={','.join(bams)}" for fa, bams in pileup_groups(wc.ref, wc.cohort).items()
        ),
    resources:
        mem_mb=8000,
        runtime=lambda wc, attempt: 720 * attempt,
    log:
        "logs/cohort/{ref}/{cohort}/counts_{chunk}.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/counts_{wildcards.ref}_{wildcards.cohort}_{wildcards.chunk}
        mkdir -p $tmp
        bedtools intersect -u -a <(awk 'BEGIN{{OFS="\\t"}}{{print $1,$2-1,$2}}' {input.sites}) \
            -b {input.chunk} | awk 'BEGIN{{OFS="\\t"}}{{print $1,$3}}' > $tmp/sites.tsv
        if [ ! -s $tmp/sites.tsv ]; then : | gzip > {output}; rm -rf $tmp; exit 0; fi
        # one pileup per calling reference (pseudo modes: per genome), so each
        # sample's REF base is its own genome's base
        : > {log}
        for g in {params.groups}; do
            echo "${{g#*=}}" | tr ',' '\\n' > $tmp/bams.txt
            bcftools mpileup -f "${{g%%=*}}" -R {input.chunk} -T $tmp/sites.tsv -b $tmp/bams.txt \
                {params.mpileup} -Ou 2>> {log} \
              | bcftools query -f '[%CHROM\\t%POS\\t%REF\\t%ALT\\t%SAMPLE\\t%AD\\t%ADF\\t%ADR\\n]' 2>> {log}
        done | gzip > {output}
        rm -rf $tmp
        """


rule cohort_counts:
    input:
        expand("results/cohort/{{ref}}/{{cohort}}/counts/{chunk}.tsv.gz", chunk=CHUNKS),
    output:
        "results/cohort/{ref}/{cohort}/counts.tsv.gz",
    log:
        "logs/cohort/{ref}/{cohort}/counts.log",
    shell:
        "cat {input} > {output} 2> {log}"
