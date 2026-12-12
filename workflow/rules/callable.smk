# Callable bases per sample, on that sample's own alignment to each reference.
# Rewrite of threeBears _13 (which used -q 10 base quality as "depth > 10").
# Callable = exon territory, depth >= min_depth after the same MAPQ / base
# quality filters as the callers, minus excluded regions (IG/TR, user BED).
# Every sample has its own denominator; a base counts only where that sample
# has confident coverage. ibd_callable_bp is the same restricted to the
# IBD-with-B6 set (shared exons inside IBD windows).


rule callable_bases:
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        territory="results/refs/{ref}/territory.bed",
        exclude="results/refs/{ref}/exclude.bed",
        ibd="results/refs/{ref}/ibd_b6_territory.bed",
        fa="results/refs/{ref}/genome.fa",
        fai="results/refs/{ref}/genome.fa.fai",
    output:
        bed="results/callable/{ref}/{sample}.bed",
        summary="results/callable/{ref}/{sample}.summary.tsv",
    params:
        mapq=config["reads"]["min_mapq"],
        bq=config["reads"]["min_baseq"],
        min_depth=config["callable"]["min_depth"],
    resources:
        mem_mb=8000,
        runtime=240,
    log:
        "logs/callable/{ref}/{sample}.log",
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
        if [ -s {input.exclude} ]; then
            bedtools subtract -a $tmp/raw.bed -b {input.exclude} > {output.bed}
        else
            cp $tmp/raw.bed {output.bed}
        fi
        if [ -s {input.ibd} ]; then
            bedtools intersect -a {output.bed} -b {input.ibd} > $tmp/ibd.bed 2>> {log}
        else
            : > $tmp/ibd.bed
        fi
        count_bases() {{
            if [ -s "$1" ]; then
                bedtools getfasta -fi {input.fa} -bed "$1" -tab \
                  | awk 'BEGIN{{OFS="\\t"}} {{ s=toupper($2); a+=gsub(/A/,"",s); c+=gsub(/C/,"",s); g+=gsub(/G/,"",s); t+=gsub(/T/,"",s) }}
                         END {{ print a+0, c+0, g+0, t+0 }}'
            else
                printf '0\\t0\\t0\\t0\\n'
            fi
        }}
        read A C G T < <(count_bases {output.bed})
        read sA sC sG sT < <(count_bases $tmp/ibd.bed)
        printf 'sample\\tref\\tcallable_bp\\tcallable_A\\tcallable_C\\tcallable_G\\tcallable_T\\tibd_callable_bp\\tibd_A\\tibd_C\\tibd_G\\tibd_T\\n' > {output.summary}
        printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' {wildcards.sample} {wildcards.ref} \
            $((A+C+G+T)) $A $C $G $T $((sA+sC+sG+sT)) $sA $sC $sG $sT >> {output.summary}
        rm -rf $tmp
        """
