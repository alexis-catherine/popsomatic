# Callable bases.
#
# 1. callable_raw (per sample, own alignment): exon territory, depth >=
#    callable.min_depth after MAPQ / base-quality filters on the end-masked
#    BAM (so read-end and junction masking matches the callers), minus
#    excluded regions (IG/TR, user BED).
# 2. cohort_coverage (per cohort): for each base, which animals of the cohort
#    have raw-callable coverage there (union over each animal's samples).
# 3. callable_final (per sample): raw callable bases where at least
#    pon.min_covered_animals OTHER animals of the cohort are also covered, so
#    that "absent from the panel of normals" means "looked for and not seen"
#    rather than "not covered". Calls outside this BED are dropped and the
#    same BED is the rate denominator. The whole antibody loci leave here.
# The final BED's base composition, trinucleotide opportunity and IBD-with-B6
# share are summarised for rates and signature fitting.


rule callable_raw:
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        territory="results/refs/{ref}/territory.bed",
        exclude="results/refs/{ref}/exclude.bed",
    output:
        "results/callable/{ref}/{sample}.raw.bed",
    params:
        mapq=config["reads"]["min_mapq"],
        bq=config["reads"]["min_baseq"],
        min_depth=config["callable"]["min_depth"],
    resources:
        mem_mb=8000,
        runtime=240,
    log:
        "logs/callable/{ref}/{sample}.raw.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/callable_{wildcards.ref}_{wildcards.sample}
        mkdir -p $tmp
        samtools depth -a -s -Q {params.mapq} -q {params.bq} -b {input.territory} {input.bam} 2> {log} \
          | awk -v m={params.min_depth} 'BEGIN{{OFS="\\t"}}
                $3>=m {{ if ($1==c && $2==e+1) {{ e=$2 }} else {{ if (c!="") print c,s-1,e; c=$1; s=$2; e=$2 }} }}
                END {{ if (c!="") print c,s-1,e }}' > $tmp/raw.bed
        if [ -s {input.exclude} ] && [ -s $tmp/raw.bed ]; then
            bedtools subtract -a $tmp/raw.bed -b {input.exclude} > {output}
        else
            cp $tmp/raw.bed {output}
        fi
        rm -rf $tmp
        """


rule cohort_coverage:
    input:
        beds=lambda wc: expand(
            "results/callable/{{ref}}/{s}.raw.bed", s=cohort_samples(wc.ref, wc.cohort)
        ),
    output:
        "results/cohort/{ref}/{cohort}/animal_coverage.bed",
    params:
        animals=lambda wc: [samples.loc[s, "animal"] for s in cohort_samples(wc.ref, wc.cohort)],
    log:
        "logs/cohort/{ref}/{cohort}/animal_coverage.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        exec 2> {log}
        tmp={resources.tmpdir}/cov_{wildcards.ref}_{wildcards.cohort}
        rm -rf $tmp && mkdir -p $tmp
        beds=({input.beds}); animals=({params.animals})
        for i in "${{!beds[@]}}"; do cat "${{beds[$i]}}" >> "$tmp/${{animals[$i]}}.bed"; done
        files=(); names=()
        for f in $tmp/*.bed; do
            sort -k1,1 -k2,2n "$f" | bedtools merge > "$f.m"
            if [ -s "$f.m" ]; then files+=("$f.m"); names+=("$(basename "$f" .bed)"); fi
        done
        if [ ${{#files[@]}} -eq 0 ]; then : > {output}
        elif [ ${{#files[@]}} -eq 1 ]; then awk -v n="${{names[0]}}" 'BEGIN{{OFS="\\t"}}{{print $1,$2,$3,1,n}}' "${{files[0]}}" > {output}
        else bedtools multiinter -i "${{files[@]}}" -names "${{names[@]}}" | cut -f1-5 > {output}
        fi
        rm -rf $tmp
        """


rule callable_final:
    input:
        raw="results/callable/{ref}/{sample}.raw.bed",
        coverage=lambda wc: f"results/cohort/{wc.ref}/{samples.loc[wc.sample, 'cohort']}/animal_coverage.bed",
        # genomes built from founder haplotypes: drop breakpoint gaps, founder
        # indels (genotypes.smk genome_mask) and RNA hom-alt sites (rna_homalt);
        # every mode: the whole antibody loci (exclude_ig_loci). Here and not in
        # callable_raw, so that the panel of normals and Mutect2 don't rerun
        mask=lambda wc: genome_masks(wc.sample) + ig_loci(wc.ref),
    output:
        "results/callable/{ref}/{sample}.bed",
    resources:
        mem_mb=lambda wc, attempt: 8000 * attempt,
        runtime=lambda wc, attempt: 120 * attempt,
    params:
        animal=lambda wc: samples.loc[wc.sample, "animal"],
        min_other=config["pon"]["min_covered_animals"],
    log:
        "logs/callable/{ref}/{sample}.final.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        exec 2> {log}
        # Bases covered in >= k other animals, merged: animal_coverage.bed has
        # one row per stretch between any two libraries' boundaries (tens of
        # millions of rows for 225 libraries), and bedtools intersect holds
        # its -b file in memory: unmerged, those rows can exhaust memory.
        awk -v a={params.animal} -v k={params.min_other} 'BEGIN{{OFS="\\t"}}
            {{ own = index("," $5 ",", "," a ",") > 0;
               if ($4 - own >= k) print $1,$2,$3 }}' {input.coverage} \\
          | bedtools merge > {output}.others
        if [ -s {input.raw} ] && [ -s {output}.others ]; then
            bedtools intersect -a {input.raw} -b {output}.others | sort -k1,1 -k2,2n | bedtools merge > {output}.kept
            # (no `cat | grep -q`: with pipefail, grep's early exit fails cat
            # with SIGPIPE on a large mask and the mask would be skipped)
            if [ -n "{input.mask}" ] && awk 'NF {{ f = 1 }} END {{ exit !f }}' {input.mask}; then
                cat {input.mask} | sort -k1,1 -k2,2n | bedtools merge > {output}.mask
                bedtools subtract -a {output}.kept -b {output}.mask > {output}
                rm -f {output}.mask
            else
                mv {output}.kept {output}
            fi
            rm -f {output}.kept
        else
            : > {output}
        fi
        rm -f {output}.others
        """


rule opportunity:
    """Callable base composition, IBD-with-B6 share, and trinucleotide
    opportunity (32 pyrimidine-centred contexts) of each sample's final
    callable BED, on the genome that sample was aligned to."""
    input:
        bed="results/callable/{ref}/{sample}.bed",
        ibd="results/refs/{ref}/ibd_b6_territory.bed",
        fa=lambda wc: call_fa(wc.sample, wc.ref),
        fai=lambda wc: call_fai(wc.sample, wc.ref),
    output:
        summary="results/callable/{ref}/{sample}.summary.tsv",
        trinuc="results/callable/{ref}/{sample}.trinuc.tsv",
    resources:
        mem_mb=4000,
        runtime=120,
    log:
        "logs/callable/{ref}/{sample}.opportunity.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/opportunity.py"


rule strand_opportunity:
    """Sense-strand trinucleotide opportunity: the callable bases inside
    genes of one strand, read as the transcript reads them. The denominator
    of substitution classes that are counted on one transcript strand only
    (sense G>A, sense T>C, ...; see primary_set and editing.ag_policy)."""
    input:
        bed="results/callable/{ref}/{sample}.bed",
        genes="results/refs/{ref}/genes.bed",
        fa=lambda wc: call_fa(wc.sample, wc.ref),
        fai=lambda wc: call_fai(wc.sample, wc.ref),
    output:
        "results/callable/{ref}/{sample}.strand_trinuc.tsv",
    resources:
        mem_mb=4000,
        runtime=120,
    log:
        "logs/callable/{ref}/{sample}.strand_opportunity.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/strand_opportunity.py"
