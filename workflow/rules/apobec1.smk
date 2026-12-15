# APOBEC1 (C-to-U) editing, measured per library and independent of the
# somatic calls: the counterpart of the A-to-I editing index.
#
#   known sites   edited-read fraction at known APOBEC1 sites
#                 (editing.c2u_sites, on the anchor reference; lifted to the
#                 other references like the A-to-I sites)
#   3' UTR index  sense C-to-U mismatches per sense C read in callable 3' UTRs,
#                 with sense G-to-A as the noise baseline
#   expression    Apobec1 fragments per million uniquely mapped fragments
#
# The lifted site BED is also the default editing.c2u_bed, so calls at these
# sites are flagged known_c2u (and left out of the primary set).


import os


def _resource_path(p):
    """Config paths may be relative to the working directory or to the repo."""
    if not p or "://" in p or os.path.isabs(p) or os.path.exists(p):
        return p
    alt = os.path.join(workflow.basedir, "..", p)
    return os.path.normpath(alt) if os.path.exists(alt) else p


C2U_SITES = _resource_path(EDIT.get("c2u_sites", "") or "")


rule c2u_sites_anchor:
    """Known APOBEC1 sites on the anchor reference (BED6, transcript strand)."""
    output:
        "results/refs/" + EDIT["anchor"] + "/c2u_sites.bed",
    params:
        src=C2U_SITES,
        scripts=SCRIPTS,
    log:
        "logs/refs/c2u_sites_anchor.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        if [ -z '{params.src}' ]; then echo 'no editing.c2u_sites' > {log}; : > {output}; exit 0; fi
        bash {params.scripts}/fetch_resource.sh '{params.src}' {output}.tmp > {log} 2>&1
        grep -v -E '^(#|track|browser)' {output}.tmp | awk 'BEGIN{{FS=OFS="\\t"}} NF>=6 {{print $1,$2,$3,$4,$5,$6}}' \
            | sort -k1,1 -k2,2n -u > {output}
        rm -f {output}.tmp
        echo "C-to-U sites: $(wc -l < {output})" >> {log}
        """


rule c2u_sites_lift:
    """Place anchor C-to-U sites on another assembly by aligning +/- flank bp."""
    input:
        sites="results/refs/" + EDIT["anchor"] + "/c2u_sites.bed",
        src_fa="results/refs/" + EDIT["anchor"] + "/genome.fa",
        src_fai="results/refs/" + EDIT["anchor"] + "/genome.fa.fai",
        mmi="results/refs/{ref}/genome.mmi",
    output:
        "results/refs/{ref}/c2u_sites.lifted.bed",
    params:
        flank=config["liftover"]["flank"],
        min_mapq=config["liftover"]["min_mapq"],
        fmt="bed",
    threads: 4
    resources:
        mem_mb=lambda wc, attempt: 32000 + 16000 * (attempt - 1),
    log:
        "logs/refs/{ref}/c2u_sites_lift.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/liftover_by_flank.py"


def c2u_sites(wc):
    if wc.ref == EDIT["anchor"]:
        return f"results/refs/{wc.ref}/c2u_sites.bed"
    return f"results/refs/{wc.ref}/c2u_sites.lifted.bed"


def known_c2u_bed(wc):
    """editing.c2u_bed[ref] when given, else the lifted known sites."""
    own = (EDIT.get("c2u_bed") or {}).get(wc.ref)
    if own:
        return own
    return c2u_sites(wc) if C2U_SITES else []


APOBEC1_GENES = EDIT.get("apobec1_gene", ["Apobec1"])
if isinstance(APOBEC1_GENES, str):
    APOBEC1_GENES = [APOBEC1_GENES]


rule apobec1_exons:
    """Merged exons of Apobec1 (editing.apobec1_gene: gene names or IDs)."""
    input:
        gtf="results/refs/{ref}/annotation.gtf",
    output:
        "results/refs/{ref}/apobec1_exons.bed",
    params:
        genes="|".join(APOBEC1_GENES),
    log:
        "logs/refs/{ref}/apobec1_exons.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        awk -F'\\t' -v g='{params.genes}' 'BEGIN{{n=split(g,a,"|"); for(i=1;i<=n;i++) want[a[i]]=1; OFS="\\t"}}
            $3=="exon" {{ id=""; nm=""
              if (match($9, /gene_id "[^"]+"/)) id=substr($9, RSTART+9, RLENGTH-10)
              if (match($9, /gene_name "[^"]+"/)) nm=substr($9, RSTART+11, RLENGTH-12)
              if ((id in want) || (nm in want)) print $1, $4-1, $5 }}' {input.gtf} \
          | sort -k1,1 -k2,2n | {{ bedtools merge -i - || true; }} > {output}
        echo "Apobec1 exon bp: $(awk '{{s+=$3-$2}} END{{print s+0}}' {output})" > {log}
        """


rule apobec1_index:
    """Per-library APOBEC1 counts: known sites, 3' UTR C-to-U index, Apobec1
    expression (scripts/apobec1_index.sh)."""
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        fa=lambda wc: call_fa(wc.sample, wc.ref),
        fai=lambda wc: call_fai(wc.sample, wc.ref),
        sites=c2u_sites,
        utr3="results/refs/{ref}/utr3.bed",
        # raw callable bases: the index must not depend on cohort size
        callable="results/callable/{ref}/{sample}.raw.bed",
        exons="results/refs/{ref}/apobec1_exons.bed",
        star_logs=lambda wc: expand(
            "results/star/{{ref}}/{{sample}}/{unit}.Log.final.out", unit=sample_units(wc.sample)
        ),
    output:
        sites="results/editing/{ref}/{sample}.c2u_sites.tsv",
        index="results/editing/{ref}/{sample}.c2u_index.tsv",
    params:
        mpileup=MPILEUP,
        min_mapq=config["reads"]["min_mapq"],
        scripts=SCRIPTS,
    resources:
        mem_mb=4000,
        runtime=240,
    log:
        "logs/editing/{ref}/{sample}.c2u.log",
    conda:
        "../envs/tools.yaml"
    shell:
        "bash {params.scripts}/apobec1_index.sh {wildcards.sample} {input.bam} {input.fa} "
        "{input.sites} {input.utr3} {input.callable} {input.exons} {params.min_mapq} "
        "{resources.tmpdir}/c2u_{wildcards.ref}_{wildcards.sample} {output.sites} {output.index} "
        "'{params.mpileup}' {input.star_logs} > {log} 2>&1"


rule apobec1_summary:
    """Cohort tables: per-library APOBEC1 activity (with sample metadata),
    per-site long table, and a by-tissue summary."""
    input:
        samples="results/samples.resolved.tsv",
        index=lambda wc: expand(
            "results/editing/{{ref}}/{s}.c2u_index.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
        sites=lambda wc: expand(
            "results/editing/{{ref}}/{s}.c2u_sites.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
    output:
        per_sample="results/editing/{ref}/{cohort}.apobec1.tsv",
        sites="results/editing/{ref}/{cohort}.apobec1_sites.tsv",
        by_tissue="results/editing/{ref}/{cohort}.apobec1_by_tissue.tsv",
    params:
        min_depth=EDIT.get("c2u_min_depth", 10),
    log:
        "logs/editing/{ref}/{cohort}.apobec1.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/apobec1_summary.R"
