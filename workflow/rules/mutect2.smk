# Mutect2 tumor-only per sample with the cohort's recurrence panel of normals.
# Ported from threeBears _05b/_06b, adding the PoN, an optional F1R2
# read-orientation model (mutect2.orientation_model, off by default: in a
# stranded RNA-seq library every read at a locus has the same F1R2/F2R1
# orientation, so the model flags most true SNVs as orientation artifacts), MAPQ-aware inputs, optional germline resource, and (DO mode) the
# other tissues of the same animal as matched normals.


def matched_normals(wc):
    cohort = samples.loc[wc.sample, "cohort"]
    if not config["modes"][cohort_mode(cohort)]["matched_normals"]:
        return []
    animal = samples.loc[wc.sample, "animal"]
    return [
        s
        for s in cohort_samples(wc.ref, cohort)
        if s != wc.sample and samples.loc[s, "animal"] == animal
    ]


def sample_pon(wc):
    return f"results/cohort/{wc.ref}/{samples.loc[wc.sample, 'cohort']}/pon.vcf.gz"


def germline_resource_arg(wc):
    gr = config["mutect2"].get("germline_resource", {}) or {}
    return f"--germline-resource {gr[wc.ref]}" if gr.get(wc.ref) else ""


rule mutect2_chunk:
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        normals=lambda wc: expand("results/bam/{{ref}}/{n}.bam", n=matched_normals(wc)),
        pon=sample_pon,
        pon_tbi=lambda wc: sample_pon(wc) + ".tbi",
        chunk="results/refs/{ref}/chunks/{chunk}.bed",
        fa=lambda wc: calling_fa(wc.sample, wc.ref),
        fai=lambda wc: calling_fai(wc.sample, wc.ref),
        dict=lambda wc: calling_dict(wc.sample, wc.ref),
    output:
        vcf=temp("results/mutect2/{ref}/{sample}/chunks/{chunk}.vcf.gz"),
        tbi=temp("results/mutect2/{ref}/{sample}/chunks/{chunk}.vcf.gz.tbi"),
        stats=temp("results/mutect2/{ref}/{sample}/chunks/{chunk}.vcf.gz.stats"),
        f1r2=temp("results/mutect2/{ref}/{sample}/chunks/{chunk}.f1r2.tar.gz"),
    params:
        normals=lambda wc: " ".join(
            f"-I results/bam/{wc.ref}/{n}.bam -normal {n}" for n in matched_normals(wc)
        ),
        germline=germline_resource_arg,
        extra=config["mutect2"]["extra"],
    threads: 2
    resources:
        mem_mb=8000,
        runtime=720,
    log:
        "logs/mutect2/{ref}/{sample}/{chunk}.log",
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        gatk --java-options "-Xmx6g" Mutect2 -R {input.fa} -I {input.bam} {params.normals} \
            -L {input.chunk} --panel-of-normals {input.pon} {params.germline} \
            --f1r2-tar-gz {output.f1r2} --native-pair-hmm-threads {threads} \
            {params.extra} -O {output.vcf} --tmp-dir {resources.tmpdir} > {log} 2>&1
        """


rule mutect2_filter:
    input:
        vcfs=expand("results/mutect2/{{ref}}/{{sample}}/chunks/{chunk}.vcf.gz", chunk=CHUNKS),
        stats=expand("results/mutect2/{{ref}}/{{sample}}/chunks/{chunk}.vcf.gz.stats", chunk=CHUNKS),
        f1r2=expand("results/mutect2/{{ref}}/{{sample}}/chunks/{chunk}.f1r2.tar.gz", chunk=CHUNKS),
        fa=lambda wc: calling_fa(wc.sample, wc.ref),
        fai=lambda wc: calling_fai(wc.sample, wc.ref),
        dict=lambda wc: calling_dict(wc.sample, wc.ref),
    output:
        vcf="results/mutect2/{ref}/{sample}.filtered.vcf.gz",
        tsv="results/mutect2/{ref}/{sample}.pass_snvs.tsv",
        fstats="results/mutect2/{ref}/{sample}.filtering_stats.tsv",
    params:
        vcfs=lambda wc, input: " ".join(f"-I {v}" for v in input.vcfs),
        stats=lambda wc, input: " ".join(f"-stats {s}" for s in input.stats),
        f1r2=lambda wc, input: " ".join(f"-I {f}" for f in input.f1r2),
        orientation=int(bool(config["mutect2"].get("orientation_model", False))),
    resources:
        mem_mb=12000,
        runtime=240,
    log:
        "logs/mutect2/{ref}/{sample}.filter.log",
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/m2f_{wildcards.ref}_{wildcards.sample}
        mkdir -p $tmp
        gatk MergeVcfs {params.vcfs} -O $tmp/merged.vcf.gz > {log} 2>&1
        gatk MergeMutectStats {params.stats} -O $tmp/merged.stats >> {log} 2>&1
        ob=""
        if [ {params.orientation} -eq 1 ]; then
            gatk LearnReadOrientationModel {params.f1r2} -O $tmp/ob.tar.gz >> {log} 2>&1
            ob="--ob-priors $tmp/ob.tar.gz"
        fi
        gatk FilterMutectCalls -R {input.fa} -V $tmp/merged.vcf.gz --stats $tmp/merged.stats \
            $ob --filtering-stats {output.fstats} -O {output.vcf} >> {log} 2>&1
        printf 'sample\\tchrom\\tpos\\tref\\talt\\tm2_af\\n' > {output.tsv}
        bcftools norm -m- {output.vcf} 2>> {log} \
          | bcftools view -f PASS -v snps -s {wildcards.sample} 2>> {log} \
          | bcftools query -f '{wildcards.sample}\\t%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AF]\\n' >> {output.tsv}
        rm -rf $tmp
        """
