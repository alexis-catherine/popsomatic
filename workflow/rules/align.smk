# STAR alignment to each reference, then GATK RNA prep.
# Ported from threeBears _01 (STAR) and _03/_04 (read groups, MarkDuplicates,
# SplitNCigarReads), with the audit's fixes:
#   * calling uses STAR's genome BAM, never RSEM's transcriptome-projected BAM
#   * read groups set at alignment, LB = sample, so duplicates are marked
#     after merging lanes of the same library
#   * unique reads get MAPQ 60 (GATK discards MAPQ 255)
#   * WASP filtering at germline hets (haplotype-derived for bxd / cc / do,
#     or the sample sheet germline_vcf)
#   * modes with reference: pseudo align to the genome's SNV pseudo-reference


def star_rg(wc):
    return f"ID:{wc.unit} SM:{wc.sample} LB:{wc.sample} PL:ILLUMINA PU:{wc.unit}"


def wasp_vcf(wc):
    """Heterozygous SNVs for WASP: the genome's haplotype-derived het VCF,
    else the sample sheet germline_vcf. Only on the common reference."""
    if wc.ref != COMMON:
        return []
    if samples.loc[wc.sample, "genome"]:
        return f"results/genotypes/genomes/{samples.loc[wc.sample, 'genome']}.het.vcf"
    return germline_vcf(wc.sample) or []


def star_wasp(wc, input):
    """WASP arguments; the shell drops them when the VCF has no SNP records
    (an inbred line without residual heterozygosity), which STAR rejects."""
    if input.wasp:
        v = input.wasp
        src = f"<(bcftools view -v snps -H {v} | cut -f1-10)" if v.endswith("gz") else v
        return (f"--waspOutputMode SAMtag --varVCFfile {src} "
                "--outSAMattributes NH HI AS nM NM MD vA vG vW")
    return "--outSAMattributes NH HI AS nM NM MD"


rule star_align:
    input:
        fq=fastqs,
        index=lambda wc: star_index_for(wc.sample, wc.ref),
        wasp=wasp_vcf,
    output:
        bam=temp("results/star/{ref}/{sample}/{unit}.bam"),
        sj="results/star/{ref}/{sample}/{unit}.SJ.out.tab",
        final_log="results/star/{ref}/{sample}/{unit}.Log.final.out",
    # align (and free temporary FASTQs) before starting more downloads
    priority: 10
    params:
        rg=star_rg,
        wasp=star_wasp,
        extra=config["star"]["extra"],
    threads: 8
    resources:
        mem_mb=40000,
        runtime=360,
    log:
        "logs/star/{ref}/{sample}/{unit}.log",
    conda:
        "../envs/star.yaml"
    shell:
        """
        set -euo pipefail
        pfx={resources.tmpdir}/star_{wildcards.ref}_{wildcards.sample}_{wildcards.unit}/
        mkdir -p $pfx
        WASP="{params.wasp}"; note=""
        wasp_vcf="{input.wasp}"
        if [ -n "$wasp_vcf" ]; then
            n=$( (case "$wasp_vcf" in *gz) zcat "$wasp_vcf";; *) cat "$wasp_vcf";; esac) | grep -v -m1 '^#' | wc -l || true)
            if [ "$n" -eq 0 ]; then
                note="no heterozygous SNVs in $wasp_vcf: WASP off"
                WASP="--outSAMattributes NH HI AS nM NM MD"
            fi
        fi
        eval STAR --runThreadN {threads} --genomeDir {input.index} \
            --readFilesIn {input.fq} --readFilesCommand zcat \
            --outFileNamePrefix $pfx --outSAMtype BAM SortedByCoordinate \
            --outSAMattrRGline {params.rg} $WASP {params.extra} > {log} 2>&1
        [ -z "$note" ] || echo "$note" >> {log}
        mv $pfx/Aligned.sortedByCoord.out.bam {output.bam}
        mv $pfx/SJ.out.tab {output.sj}
        mv $pfx/Log.final.out {output.final_log}
        rm -rf $pfx
        """


rule merge_markdup:
    """Merge units of a sample, drop WASP failures, then mark duplicates
    across all lanes of the library."""
    input:
        lambda wc: expand("results/star/{{ref}}/{{sample}}/{unit}.bam", unit=sample_units(wc.sample)),
    output:
        bam=temp("results/bam/{ref}/{sample}.markdup.bam"),
        metrics="results/qc/{ref}/{sample}.markdup_metrics.txt",
    threads: 4
    resources:
        # MarkDuplicates peaked at the 24 GB limit on a 30M-pair liver
        # library (CHPC, Dec 2026); retries get 16 GB more each.
        mem_mb=lambda wc, attempt: 32000 + 16000 * (attempt - 1),
        runtime=360,
    log:
        "logs/bam/{ref}/{sample}.markdup.log",
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/md_{wildcards.ref}_{wildcards.sample}
        rm -rf $tmp && mkdir -p $tmp
        # Java heap = job memory minus 8 GB for JVM overhead and samtools,
        # but never less than 3/4 of the job memory, so small (test or
        # chromosome-subset) jobs still get a positive heap (#25).
        mem={resources.mem_mb}
        xmx=$(( mem - 8000 ))
        floor=$(( mem * 3 / 4 ))
        if [ "$xmx" -lt "$floor" ]; then xmx=$floor; fi
        # Append, so a retry keeps the failed attempt's messages.
        echo "== $(date) mem_mb={resources.mem_mb} Xmx=${{xmx}}m" >> {log}
        samtools merge -@ {threads} -f -o $tmp/merged.bam {input} 2>> {log}
        # WASP: keep reads without vW or with vW:i:1 (passed).
        samtools view -@ {threads} -b -e '!([vW]) || [vW]==1' -o $tmp/wasp.bam $tmp/merged.bam 2>> {log}
        gatk --java-options "-Xmx${{xmx}}m" MarkDuplicates -I $tmp/wasp.bam -O {output.bam} \
            -M {output.metrics} --TMP_DIR $tmp >> {log} 2>&1
        rm -rf $tmp
        """


rule split_n_cigar:
    """SplitNCigarReads: one record per exon block, with overhangs into
    introns clipped. Read-end masking later therefore also masks junctions."""
    input:
        bam="results/bam/{ref}/{sample}.markdup.bam",
        fa=lambda wc: call_fa(wc.sample, wc.ref),
        fai=lambda wc: call_fai(wc.sample, wc.ref),
        dict=lambda wc: call_dict(wc.sample, wc.ref),
    output:
        bam=temp("results/bam/{ref}/{sample}.split.bam"),
    resources:
        mem_mb=16000,
        runtime=600,
    log:
        "logs/bam/{ref}/{sample}.split.log",
    conda:
        "../envs/gatk.yaml"
    shell:
        """
        gatk --java-options "-Xmx12g" SplitNCigarReads -R {input.fa} -I {input.bam} \
            -O {output.bam} --tmp-dir {resources.tmpdir} --create-output-bam-index false > {log} 2>&1
        """


rule mask_block_ends:
    """Set base quality to 2 within reads.end_mask bp of every aligned block
    end (read ends, clips, indels, splice junctions). Callable depth, pileups,
    Mutect2 and read support then all use the same masked bases, so the
    numerator and denominator of every rate match."""
    input:
        bam="results/bam/{ref}/{sample}.split.bam",
    output:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
    params:
        end_mask=config["reads"]["end_mask"],
        maskq=2,
    threads: 4
    resources:
        mem_mb=4000,
        runtime=240,
    log:
        "logs/bam/{ref}/{sample}.mask.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/mask_block_ends.py"
