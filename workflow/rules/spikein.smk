# Spike-in recall: how many true clonal SNVs each sample would yield.
#
#   spikein_plant   : N known SNVs at target VAFs (spikein.vafs) planted into
#                     the sample's final BAM, at sites of its final callable
#                     BED (the burden denominator); reads near the sites only
#   spikein_mutect2 : Mutect2 + FilterMutectCalls on those sites, with the
#                     cohort panel of normals and (DO) matched normals, as in
#                     the real run
#   spikein_counts  : cohort pileup at those sites with the spiked BAM in
#                     place of the sample's own (for the beta-binomial caller,
#                     whose background is the other animals)
#   spikein_eval    : per site, detected by Mutect2 / beta-binomial / both,
#                     and by the final read filters (alt reads, both strands,
#                     VAF cap and/or germline-het test)
#   spikein_summary : recall by sample, line and VAF; burden corrected by
#                     each sample's recall
#
# BAM-level spiking measures caller and filter sensitivity at each sample's
# real depth, base qualities and masking. It does not measure alignment bias
# against alt-carrying reads (a FASTQ-level spike would).

SPIKE = {
    "enabled": True, "n_sites": 200, "vafs": [0.05, 0.1, 0.15, 0.2, 0.25], "check_vafs": [0.3],
    "min_spacing": 300, "window": 500, "seed": 1, **(config.get("spikein") or {}),
}
# vafs: the recall estimate (recall_both "all", burden_corrected). check_vafs:
# planted too, reported per VAF only, to show what the VAF cap or het test
# costs near its edge; they never enter the recall used for correction. A VAF
# listed in both counts as an estimate VAF (configs written before check_vafs).
SPIKE_VAFS = [float(v) for v in SPIKE["vafs"]]
SPIKE_CHECK_VAFS = [float(v) for v in (SPIKE["check_vafs"] or []) if float(v) not in SPIKE_VAFS]
SPIKE_ALL_VAFS = SPIKE_VAFS + SPIKE_CHECK_VAFS


def spikein_haplotypes(wc):
    """Founder haplotype blocks for cohorts that have them (BXD, CC, DO), on
    the common reference where they are defined, so that recall can be split
    by haplotype (issue #20: is sensitivity equal in B and D blocks?)."""
    if wc.ref != COMMON or geno_source(wc.cohort) == "none":
        return []
    return [f"results/genotypes/{wc.cohort}/haplotypes.tsv"]


def spikein_targets():
    if not SPIKE["enabled"]:
        return []
    return [f"results/spikein/{ref}/{cohort}.recall.tsv" for ref, cohort in REF_COHORTS]


rule spikein_plant:
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        callable="results/callable/{ref}/{sample}.bed",
        candidates=lambda wc: f"results/cohort/{wc.ref}/{samples.loc[wc.sample, 'cohort']}/sites.tsv",
        fa=lambda wc: call_fa(wc.sample, wc.ref),
        fai=lambda wc: call_fai(wc.sample, wc.ref),
    output:
        bam=temp("results/spikein/{ref}/{sample}/spiked.bam"),
        bai=temp("results/spikein/{ref}/{sample}/spiked.bam.bai"),
        truth="results/spikein/{ref}/{sample}/truth.tsv",
        bed="results/spikein/{ref}/{sample}/sites.bed",
        sites="results/spikein/{ref}/{sample}/sites.tsv",
    params:
        n_sites=SPIKE["n_sites"],
        vafs=SPIKE_ALL_VAFS,
        min_spacing=SPIKE["min_spacing"],
        window=SPIKE["window"],
        seed=SPIKE["seed"],
        min_depth=config["callable"]["min_depth"],
        min_mapq=config["reads"]["min_mapq"],
        min_bq=config["reads"]["min_baseq"],
    resources:
        mem_mb=4000,
        runtime=120,
    log:
        "logs/spikein/{ref}/{sample}/plant.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/spikein_plant.py"


rule spikein_mutect2:
    input:
        bam="results/spikein/{ref}/{sample}/spiked.bam",
        bai="results/spikein/{ref}/{sample}/spiked.bam.bai",
        bed="results/spikein/{ref}/{sample}/sites.bed",
        normals=lambda wc: expand("results/bam/{{ref}}/{n}.bam", n=matched_normals(wc)),
        pon=sample_pon,
        pon_tbi=lambda wc: sample_pon(wc) + ".tbi",
        fa=lambda wc: calling_fa(wc.sample, wc.ref),
        fai=lambda wc: calling_fai(wc.sample, wc.ref),
        dict=lambda wc: calling_dict(wc.sample, wc.ref),
        fstats="results/mutect2/{ref}/{sample}.filtering_stats.tsv",
    output:
        "results/spikein/{ref}/{sample}/mutect2_pass.tsv",
    params:
        normals=lambda wc: " ".join(
            f"-I results/bam/{wc.ref}/{n}.bam -normal {n}" for n in matched_normals(wc)
        ),
        germline=germline_resource_arg,
        extra=config["mutect2"]["extra"],
    threads: 2
    resources:
        mem_mb=8000,
        runtime=240,
    log:
        "logs/spikein/{ref}/{sample}/mutect2.log",
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/spk_{wildcards.ref}_{wildcards.sample}
        mkdir -p $tmp
        gatk --java-options "-Xmx6g" Mutect2 -R {input.fa} -I {input.bam} {params.normals} \
            -L {input.bed} --interval-padding 150 --panel-of-normals {input.pon} {params.germline} \
            --native-pair-hmm-threads {threads} {params.extra} -O $tmp/raw.vcf.gz \
            --tmp-dir {resources.tmpdir} > {log} 2>&1
        # FilterMutectCalls picks its threshold from the calls it is given, and
        # these are mostly planted variants, so reuse the threshold learned on
        # the sample's real genome-wide calls instead (CONSTANT strategy).
        # GATK writes the line as "#<METADATA>threshold=0.512".
        thr=$(sed -n 's/^#<METADATA>threshold=//p' {input.fstats} | head -n 1)
        if ! printf '%s' "$thr" | grep -Eq '^[0-9.eE+-]+$'; then
            echo "ERROR: no FilterMutectCalls threshold found in {input.fstats}" >> {log}
            exit 1
        fi
        strat="--threshold-strategy CONSTANT --initial-threshold $thr"
        gatk FilterMutectCalls -R {input.fa} -V $tmp/raw.vcf.gz $strat -O $tmp/filtered.vcf.gz >> {log} 2>&1
        printf 'sample\\tchrom\\tpos\\tref\\talt\\n' > {output}
        bcftools norm -m- $tmp/filtered.vcf.gz 2>> {log} \
          | bcftools view -f PASS -v snps -s {wildcards.sample} 2>> {log} \
          | bcftools query -f '{wildcards.sample}\\t%CHROM\\t%POS\\t%REF\\t%ALT\\n' >> {output}
        rm -rf $tmp
        """


def spikein_pileup_groups(wc):
    """Cohort BAMs by calling FASTA, with this sample's spiked BAM in place
    of its own."""
    groups = {}
    for s in cohort_samples(wc.ref, samples.loc[wc.sample, "cohort"]):
        bam = (f"results/spikein/{wc.ref}/{s}/spiked.bam" if s == wc.sample
               else f"results/bam/{wc.ref}/{s}.bam")
        groups.setdefault(call_fa(s, wc.ref), []).append(bam)
    return " ".join(f"{fa}={','.join(b)}" for fa, b in sorted(groups.items()))


rule spikein_counts:
    input:
        spiked="results/spikein/{ref}/{sample}/spiked.bam",
        spiked_bai="results/spikein/{ref}/{sample}/spiked.bam.bai",
        bams=lambda wc: expand(
            "results/bam/{{ref}}/{s}.bam",
            s=[s for s in cohort_samples(wc.ref, samples.loc[wc.sample, "cohort"]) if s != wc.sample],
        ),
        bais=lambda wc: expand(
            "results/bam/{{ref}}/{s}.bam.bai",
            s=[s for s in cohort_samples(wc.ref, samples.loc[wc.sample, "cohort"]) if s != wc.sample],
        ),
        sites="results/spikein/{ref}/{sample}/sites.tsv",
        fa=lambda wc: sorted(
            {call_fa(s, wc.ref) for s in cohort_samples(wc.ref, samples.loc[wc.sample, "cohort"])}
        ),
    output:
        "results/spikein/{ref}/{sample}/counts.tsv.gz",
    params:
        mpileup=MPILEUP,
        groups=spikein_pileup_groups,
    resources:
        mem_mb=8000,
        runtime=lambda wc, attempt: 240 * attempt,
    log:
        "logs/spikein/{ref}/{sample}/counts.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/spkc_{wildcards.ref}_{wildcards.sample}
        mkdir -p $tmp
        : > {log}
        if [ ! -s {input.sites} ]; then : | gzip > {output}; rm -rf $tmp; exit 0; fi
        for g in {params.groups}; do
            echo "${{g#*=}}" | tr ',' '\\n' > $tmp/bams.txt
            # -R (regions, read through the BAM indexes) and not -T (targets,
            # which streams every BAM from start to end): the same counts
            # (tested; only the order of zero-count ALT alleles at a tie can
            # differ) in seconds instead of hours with 100+ cohort BAMs.
            bcftools mpileup -f "${{g%%=*}}" -R {input.sites} -b $tmp/bams.txt \
                {params.mpileup} -Ou 2>> {log} \
              | bcftools query -f '[%CHROM\\t%POS\\t%REF\\t%ALT\\t%SAMPLE\\t%AD\\t%ADF\\t%ADR\\n]' 2>> {log}
        done | gzip > {output}
        rm -rf $tmp
        """


rule spikein_eval:
    input:
        truth="results/spikein/{ref}/{sample}/truth.tsv",
        mutect="results/spikein/{ref}/{sample}/mutect2_pass.tsv",
        counts="results/spikein/{ref}/{sample}/counts.tsv.gz",
        samples="results/samples.resolved.tsv",
        strandedness="results/qc/{ref}/{sample}.strandedness.tsv",
        # the cohort's germline-het model, only when the het test is in use
        het_fit=lambda wc: [] if vaf_test(samples.loc[wc.sample, "mode"]) == "cap" else
        f"results/calls/{wc.ref}/{samples.loc[wc.sample, 'cohort']}.het_fit.tsv",
    output:
        "results/spikein/{ref}/{sample}/eval.tsv",
    params:
        rho=config["shearwater"]["rho"],
        pseudocount=config["shearwater"]["pseudocount"],
        fdr=config["shearwater"]["fdr"],
        sw_min_alt=config["shearwater"]["min_alt_reads"],
        sw_enabled=SW_ON,
        min_alt=config["filters"]["min_alt_reads"],
        min_alt_strand=config["filters"]["min_alt_per_strand"],
        layout=lambda wc: {wc.sample: library_layout(wc.sample)},
        max_vaf=lambda wc: config["modes"][samples.loc[wc.sample, "mode"]]["max_vaf"],
        germline_vaf_test=lambda wc: vaf_test(samples.loc[wc.sample, "mode"]),
        het_test=HET_TEST,
    log:
        "logs/spikein/{ref}/{sample}/eval.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/spikein_eval.R"


rule spikein_summary:
    input:
        evals=lambda wc: expand(
            "results/spikein/{{ref}}/{s}/eval.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
        burden="results/calls/{ref}/{cohort}.burden.tsv",
        haplotypes=spikein_haplotypes,
    output:
        sites="results/spikein/{ref}/{cohort}.sites.tsv.gz",
        recall="results/spikein/{ref}/{cohort}.recall.tsv",
        by_haplotype="results/spikein/{ref}/{cohort}.recall_by_haplotype.tsv",
        burden="results/spikein/{ref}/{cohort}.burden_corrected.tsv",
    params:
        check_vafs=SPIKE_CHECK_VAFS,
        primary_caller=PRIMARY["caller"],
        primary_min_vaf=PRIMARY.get("min_vaf") or 0,
        genomes=lambda wc: {
            s: samples.loc[s, "genome"] for s in cohort_samples(wc.ref, wc.cohort)
        },
    log:
        "logs/spikein/{ref}/{cohort}.summary.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/spikein_summary.R"
