# Reference download and preparation (ported from threeBears
# prepare_reference/*_rsem_index_genome.sh: Ensembl FASTA + GTF, STAR index
# with sjdbOverhang = read length - 1; RSEM dropped, calling uses STAR's
# genome BAM).


rule get_fasta:
    output:
        "results/refs/{ref}/genome.fa",
    params:
        src=lambda wc: ref_src(wc.ref, "fasta"),
        scripts=SCRIPTS,
    log:
        "logs/refs/{ref}/get_fasta.log",
    conda:
        "../envs/tools.yaml"
    resources:
        runtime=120,
    shell:
        "bash {params.scripts}/fetch_resource.sh '{params.src}' {output} > {log} 2>&1"


def annotation_cfg(ref):
    return config["references"][ref].get("annotation", {}) or {"method": "none"}


def annotation_inputs(wc):
    a = annotation_cfg(wc.ref)
    if a.get("method") == "liftoff":
        src = a["source_ref"]
        return {
            "target_fa": f"results/refs/{wc.ref}/genome.fa",
            "source_fa": f"results/refs/{src}/genome.fa",
        }
    return {}


rule annotation:
    """Swappable annotation module: ensembl | liftoff | none (see config)."""
    input:
        unpack(annotation_inputs),
    output:
        "results/refs/{ref}/annotation.gtf",
    params:
        method=lambda wc: annotation_cfg(wc.ref).get("method", "none"),
        gtf=lambda wc: annotation_cfg(wc.ref).get("gtf", "") or "",
        source_gtf=lambda wc: annotation_cfg(wc.ref).get("source_gtf", "") or "",
        inputs=lambda wc, input: " ".join([input.get("target_fa", ""), input.get("source_fa", "")]),
        scripts=SCRIPTS,
    threads: 8
    resources:
        mem_mb=16000,
        runtime=480,
    log:
        "logs/refs/{ref}/annotation.log",
    conda:
        "../envs/annotation.yaml"
    shell:
        """
        set -euo pipefail
        case {params.method} in
          ensembl)
            bash {params.scripts}/fetch_resource.sh '{params.gtf}' {output} > {log} 2>&1 ;;
          liftoff)
            tmp={resources.tmpdir}/liftoff_{wildcards.ref}; mkdir -p $tmp
            bash {params.scripts}/fetch_resource.sh '{params.source_gtf}' $tmp/source.gtf > {log} 2>&1
            liftoff -p {threads} -g $tmp/source.gtf -o $tmp/lifted.gff3 -u $tmp/unmapped.txt                 -dir $tmp/intermediate {params.inputs} >> {log} 2>&1
            gffread $tmp/lifted.gff3 -T -F -o {output} >> {log} 2>&1
            echo "unmapped features: $(wc -l < $tmp/unmapped.txt)" >> {log}
            rm -rf $tmp ;;
          none)
            echo 'annotation method none: empty GTF, territory = whole primary contigs' > {log}
            : > {output} ;;
          *) echo 'unknown annotation method {params.method}' > {log}; exit 1 ;;
        esac
        """


rule faidx_dict:
    input:
        "results/refs/{ref}/genome.fa",
    output:
        fai="results/refs/{ref}/genome.fa.fai",
        dict="results/refs/{ref}/genome.dict",
    log:
        "logs/refs/{ref}/faidx.log",
    conda:
        "../envs/tools.yaml"
    shell:
        "(samtools faidx {input} && samtools dict {input} -o {output.dict}) > {log} 2>&1"


IBD = config.get("ibd_b6", {"enabled": False})


def ibd_bed_input(wc):
    """IBD-with-B6 windows on this reference (empty list when disabled)."""
    if not IBD.get("enabled"):
        return []
    if IBD.get("method") == "bed":
        return IBD.get("bed", {}).get(wc.ref, [])
    return f"results/refs/{wc.ref}/ibd_b6.bed"


rule ibd_b6_windows:
    """Windows of an own-strain assembly identical by descent with B6:
    whole-assembly alignment to GRCm39 (minimap2 asm5), then per-window
    aligned fraction and divergence (PAF de:f tag)."""
    input:
        query="results/refs/{ref}/genome.fa",
        qfai="results/refs/{ref}/genome.fa.fai",
        target=f"results/refs/{IBD.get('reference', 'GRCm39')}/genome.fa",
    output:
        bed="results/refs/{ref}/ibd_b6.bed",
        paf="results/refs/{ref}/to_b6.paf.gz",
    params:
        is_b6=lambda wc: wc.ref == IBD.get("reference", "GRCm39"),
        window=IBD.get("window", 50000),
        max_div=IBD.get("max_divergence", 0.0005),
        min_frac=IBD.get("min_aligned_frac", 0.8),
        contigs_regex=config["contigs_regex"],
    threads: 16
    resources:
        mem_mb=64000,
        runtime=720,
    log:
        "logs/refs/{ref}/ibd_b6.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/ibd_windows.py"


rule shared_transcripts:
    """GRCm39 transcript IDs present in every reference in use. Strain GTFs
    from Ensembl carry projection_parent_transcript, which links each strain
    transcript to its GRCm39 parent."""
    input:
        gtfs=expand("results/refs/{ref}/annotation.gtf", ref=USED_REFS),
    output:
        "results/refs/shared_transcripts.txt",
    params:
        refs=USED_REFS,
    log:
        "logs/refs/shared_transcripts.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/shared_transcripts.py"


rule territory:
    """Exon territory on primary contigs, gene strand table, IG/TR exclusion,
    the cross-strain shared territory, and scatter chunks."""
    input:
        gtf="results/refs/{ref}/annotation.gtf",
        fai="results/refs/{ref}/genome.fa.fai",
        shared="results/refs/shared_transcripts.txt",
        ibd=ibd_bed_input,
    output:
        exons="results/refs/{ref}/territory.bed",
        genes="results/refs/{ref}/genes.bed",
        exclude="results/refs/{ref}/exclude.bed",
        utr3="results/refs/{ref}/utr3.bed",
        shared="results/refs/{ref}/shared_territory.bed",
        ibd_set="results/refs/{ref}/ibd_b6_territory.bed",
        chunks=expand("results/refs/{{ref}}/chunks/{chunk}.bed", chunk=CHUNKS),
    params:
        contigs_regex=config["contigs_regex"],
        user_exclude=lambda wc: config.get("exclude_bed", {}).get(wc.ref, ""),
    log:
        "logs/refs/{ref}/territory.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/territory.py"


rule ig_loci:
    """The whole Igh, Igk and Igl loci of this reference (exclude_ig_loci).
    A file of its own, not part of exclude.bed: a new exclude.bed would
    rerun territory, chunks and with them every Mutect2 job."""
    input:
        gtf="results/refs/{ref}/annotation.gtf",
    output:
        "results/refs/{ref}/ig_loci.bed",
    params:
        contigs_regex=config["contigs_regex"],
        max_gap=1000000,
    log:
        "logs/refs/{ref}/ig_loci.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/ig_loci.py"


rule repeats_bed:
    """Lowercase (soft-masked) runs in the Ensembl dna_sm FASTA."""
    input:
        "results/refs/{ref}/genome.fa",
    output:
        "results/refs/{ref}/repeats.bed",
    log:
        "logs/refs/{ref}/repeats.log",
    conda:
        "../envs/python.yaml"
    resources:
        mem_mb=8000,
    script:
        "../scripts/softmask_bed.py"


rule star_index:
    input:
        fa="results/refs/{ref}/genome.fa",
        gtf="results/refs/{ref}/annotation.gtf",
    output:
        directory("results/refs/{ref}/star_index"),
    params:
        overhang=config["star"]["sjdb_overhang"],
        sa=config["star"]["genome_sa_index_nbases"],
    threads: 8
    resources:
        mem_mb=40000,
        runtime=240,
    log:
        "logs/refs/{ref}/star_index.log",
    conda:
        "../envs/star.yaml"
    shell:
        """
        mkdir -p {output} {resources.tmpdir}
        rm -rf {resources.tmpdir}/star_index_{wildcards.ref}
        GTF_ARGS=""
        if [ -s {input.gtf} ]; then
            GTF_ARGS="--sjdbGTFfile {input.gtf} --sjdbOverhang {params.overhang}"
        fi
        STAR --runMode genomeGenerate --runThreadN {threads} \
            --genomeDir {output} --genomeFastaFiles {input.fa} \
            --genomeSAindexNbases {params.sa} $GTF_ARGS \
            --outTmpDir {resources.tmpdir}/star_index_{wildcards.ref} > {log} 2>&1
        """


rule minimap2_index:
    input:
        "results/refs/{ref}/genome.fa",
    output:
        "results/refs/{ref}/genome.mmi",
    threads: 4
    resources:
        mem_mb=16000,
        runtime=120,
    log:
        "logs/refs/{ref}/minimap2_index.log",
    conda:
        "../envs/python.yaml"
    shell:
        "minimap2 -x sr -t {threads} -d {output} {input} > {log} 2>&1"


# ---------------------------------------------------------------------------
# RNA editing sites
# ---------------------------------------------------------------------------
EDIT = config["editing"]


rule editing_sites_anchor:
    """Known editing sites on the anchor reference (GRCm39 by default)."""
    output:
        "results/refs/" + EDIT["anchor"] + "/editing_sites.bed",
    params:
        src=EDIT["source"],
        fmt=EDIT["format"],
        chain=EDIT.get("chain", ""),
        strip_chr=str(EDIT.get("strip_chr", True)).lower(),
        scripts=SCRIPTS,
    log:
        "logs/refs/editing_sites_anchor.log",
    conda:
        "../envs/crossmap.yaml"
    shell:
        "bash {params.scripts}/editing_sites.sh '{params.src}' '{params.fmt}' "
        "'{params.chain}' {params.strip_chr} {output} > {log} 2>&1"


rule editing_sites_lift:
    """Place anchor editing sites on another assembly by aligning +/- flank bp."""
    input:
        sites="results/refs/" + EDIT["anchor"] + "/editing_sites.bed",
        src_fa="results/refs/" + EDIT["anchor"] + "/genome.fa",
        src_fai="results/refs/" + EDIT["anchor"] + "/genome.fa.fai",
        mmi="results/refs/{ref}/genome.mmi",
    output:
        "results/refs/{ref}/editing_sites.lifted.bed",
    params:
        flank=config["liftover"]["flank"],
        min_mapq=config["liftover"]["min_mapq"],
        fmt="bed",
    threads: 4
    resources:
        # minimap2 holds the whole-genome index (~10 GB for a mouse genome)
        # plus Python's site table; 8 GB was OOM-killed on CAST_EiJ_v3.
        mem_mb=lambda wc, attempt: 32000 + 16000 * (attempt - 1),
    log:
        "logs/refs/{ref}/editing_sites_lift.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/liftover_by_flank.py"


def editing_sites(wc):
    if wc.ref == EDIT["anchor"]:
        return f"results/refs/{wc.ref}/editing_sites.bed"
    return f"results/refs/{wc.ref}/editing_sites.lifted.bed"
