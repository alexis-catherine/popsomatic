# Founder haplotypes, per-unit germline variants and pseudo-references for
# the multi-parent modes. A "genome" (wildcard gid) is the genome a sample
# comes from: the line for BXD and CC (inbred), the animal for DO.
#
#   CC / DO : GBRS reconstructs founder haplotypes from each sample's own
#             RNA-seq (genoprobs on the GRCm39 grid); samples of the same
#             genome are averaged.
#   BXD     : the standard BXD genotypes (GeneNetwork .geno), B vs D.
#
# Haplotypes x founder SNPs (MGP REL-2112, GRCm39) -> one germline VCF per
# population (a column per genome). It is used three ways:
#   1. SNV-only pseudo-reference per genome (homozygous-alt SNVs substituted
#      into GRCm39, so coordinates, annotation and territory are unchanged);
#   2. STAR WASP filtering at the genome's heterozygous sites;
#   3. a known_germline filter on calls.
# The same founder probabilities are exported to r/qtl2 (mapping.smk).

GENO = config.get("genotypes", {})
# genotypes.keep_pseudo (default true): keep each genome's pseudo-reference
# FASTAs and their .fai/.dict. As temp() files they were deleted when a run
# ended, and the next launch (calling after an `--until mask_block_ends` run,
# or any later rerun) rebuilt them and then redid every job downstream of
# them, starting with the alignments. false restores temp(), for cohorts
# with hundreds of genomes (DO) that are run start to finish in one go.
pseudo_keep = (lambda path: path) if GENO.get("keep_pseudo", True) else temp
# Between two neighbouring markers with different haplotype calls: "gap"
# leaves the interval without a haplotype (not patched, not callable);
# "midpoint" splits it (patches the wrong alleles into up to half of it).
BREAKPOINT_GAP = str(GENO.get("breakpoints", "gap")).lower() != "midpoint"


import os


def founder_strains_in_use():
    """Founder strains (VCF sample names) of the genotype sources that the
    sample sheet's cohorts actually use: a BXD-only run needs DBA_2J alone,
    not the eight CC/DO founders."""
    founders = GENO.get("founders", {})
    sources = {geno_source(c) for c in set(samples["cohort"])} - {"none"}
    strains = sorted({s for src in sources for s in founders.get(src, {}).values() if s})
    if sources and not strains:
        raise WorkflowError(f"genotypes.founders has no strains for {sorted(sources)}")
    return strains


rule founder_snps:
    """MGP founder SNPs on the exon territory (+/- 1 kb), PASS biallelic,
    restricted to the founder strains in use."""
    input:
        territory=f"results/refs/{COMMON}/territory.bed",
    output:
        vcf="results/genotypes/founder_snps.vcf.gz",
        csi="results/genotypes/founder_snps.vcf.gz.csi",
    params:
        url=GENO.get("founder_vcf", ""),
        strains=lambda wc: ",".join(founder_strains_in_use()),
    resources:
        runtime=480,
        mem_mb=8000,
    log:
        "logs/genotypes/founder_snps.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        awk 'BEGIN{{OFS="\\t"}}{{s=$2-1000; if (s<0) s=0; print $1,s,$3+1000}}' {input.territory} \
          | sort -k1,1 -k2,2n | bedtools merge > {output.vcf}.regions.bed
        bcftools view -R {output.vcf}.regions.bed -s {params.strains} -v snps -f PASS -m2 -M2 \
            '{params.url}' -Ou 2> {log} \
          | bcftools view -c 1 -Oz -o {output.vcf} 2>> {log}
        bcftools index {output.vcf} 2>> {log}
        rm -f {output.vcf}.regions.bed
        """


def gbrs_transition(wc):
    row = samples.loc[wc.sample]
    g = GENO.get("gbrs", {})
    if row["mode"] == "cc":
        return g.get("cc_transition", "tranprob.DO.G20.F.npz")
    gen = row.get("generation", "") or g.get("do_generation", 20)
    gen = min(int(gen), 100)
    sex = "M" if str(row["sex"]).upper().startswith("M") else "F"
    return f"tranprob.DO.G{gen}.{sex}.npz"


rule gbrs_sample:
    """GBRS on one sample: bowtie to the founder transcriptome, EMASE,
    quantify, reconstruct, interpolate to the GRCm39 grid, export founder
    probabilities. Commands follow the GBRS README (v1.x)."""
    input:
        fq=lambda wc: sample_fastqs(wc.sample),
        fai=f"results/refs/{COMMON}/genome.fa.fai",  # fallback chromosome lengths for GBRS
    output:
        export="results/genotypes/gbrs/{sample}.founder_probs.tsv",
        genotypes="results/genotypes/gbrs/{sample}.genotypes.tsv",
    params:
        data=GENO.get("gbrs", {}).get("data_dir", ""),
        bowtie=GENO.get("gbrs", {}).get("bowtie_index", "bowtie.transcripts"),
        transition=gbrs_transition,
        paired=lambda wc: all(unit_row(wc.sample, u)["layout"] == "PE" for u in sample_units(wc.sample)),
        r1=lambda wc: " ".join(sample_fastqs(wc.sample)[: len(sample_units(wc.sample))]),
        r2=lambda wc: " ".join(sample_fastqs(wc.sample)[len(sample_units(wc.sample)):]),
        # First N reads (per mate) only: memory of `gbrs compress` follows the
        # number of alignments (92M single-end reads, about 1.2 billion
        # alignments, went past 32 GB). Founder probabilities need far fewer
        # reads. 0 = all reads.
        max_lines=4 * int(GENO.get("gbrs", {}).get("max_reads", 30000000) or 0),
    threads: 8
    resources:
        mem_mb=lambda wc, attempt: 32000 * attempt,
        runtime=720,
    log:
        "logs/genotypes/gbrs/{sample}.log",
    container:
        GENO.get("gbrs", {}).get("container", "docker://quay.io/jaxcompsci/gbrs_py3:latest")
    shell:
        """
        set -euo pipefail
        exec > {log} 2>&1
        D={params.data}
        echo "== $(date) gbrs_sample {wildcards.sample} on $(hostname); data $D; tmpdir {resources.tmpdir}"
        # A per-job scratch folder. Fail with a clear message if the profile's
        # tmpdir can't be created (e.g. a path that doesn't exist on this cluster).
        mkdir -p "{resources.tmpdir}" || {{ echo "cannot create tmpdir {resources.tmpdir}"; exit 1; }}
        T=$(mktemp -d "{resources.tmpdir}/gbrs_{wildcards.sample}.XXXXXX")
        trap 'rm -rf "$T"' EXIT
        # GBRS >= 1.0 reads chromosome lengths from $GBRS_DATA/ref.fa.fai (and
        # founder colours from $GBRS_DATA/founder.hexcolor.info). The Zenodo
        # bundle ships the index as Mus_musculus.GRCm39.*.fa.fai. If the bundle
        # folder already has ref.fa.fai (link it there once), use it as is;
        # otherwise build a per-job view of the bundle with that name added.
        if [ -e "$D/ref.fa.fai" ]; then
            export GBRS_DATA="$D"
        else
            mkdir -p "$T/data"
            for f in "$D"/*; do
                ln -s "$f" "$T/data/$(basename "$f")" || {{ echo "link failed:"; ls -ld "$T" "$T/data" "$f"; exit 1; }}
            done
            fai=$(ls "$D"/*.fa.fai 2>/dev/null | head -1 || true)
            ln -sfn "${{fai:-$PWD/{input.fai}}}" "$T/data/ref.fa.fai"
            export GBRS_DATA="$T/data"
        fi
        echo "GBRS_DATA=$GBRS_DATA"
        mkdir -p $(dirname {output.export})
        # awk reads to the end (no SIGPIPE under pipefail, unlike head)
        align() {{ zcat $1 | awk -v n={params.max_lines} 'n == 0 || NR <= n' | bowtie -p {threads} -q -a --best --strata --sam -v 3 $D/{params.bowtie} - \
                     | samtools view -bS - > $2; }}
        align "{params.r1}" $T/r1.bam
        emase bam2emase -i $T/r1.bam -m $D/emase.fullTranscripts.info -h A,B,C,D,E,F,G,H -o $T/r1.h5
        if [ "{params.paired}" = "True" ]; then
            align "{params.r2}" $T/r2.bam
            emase bam2emase -i $T/r2.bam -m $D/emase.fullTranscripts.info -h A,B,C,D,E,F,G,H -o $T/r2.h5
            emase get-common-alignments -i $T/r1.h5 -i $T/r2.h5 -o $T/all.h5
        else
            mv $T/r1.h5 $T/all.h5
        fi
        gbrs compress -i $T/all.h5 -o $T/all.compressed.h5
        gbrs quantify -i $T/all.compressed.h5 -g $D/emase.gene2transcripts.tsv \
            -L $D/emase.pooled.fullTranscripts.info -M 4 -a -o $T/s
        gbrs reconstruct -e $T/s.multiway.genes.tpm -t $D/{params.transition} \
            -x $D/gbrs_emissions_all_tissues.avecs.npz -g $D/ref.gene_pos.ordered_ensBuild_105.npz -o $T/s
        gbrs interpolate -i $T/s.genoprobs.npz -g $D/ref.genome_grid.GRCm39.tsv \
            -p $D/ref.gene_pos.ordered_ensBuild_105.npz -o $T/s.interpolated.genoprobs.npz
        gbrs plot -i $T/s.interpolated.genoprobs.npz -o results/genotypes/gbrs/{wildcards.sample}.genome.pdf -n {wildcards.sample} || true
        gbrs export -i $T/s.interpolated.genoprobs.npz -s A,B,C,D,E,F,G,H \
            -g $D/ref.genome_grid.GRCm39.tsv -o {output.export}
        cp $T/s.genotypes.tsv {output.genotypes}
        echo "== $(date) done"
        """


_COHORT_ALL = {}
for _s, _c in zip(samples.index, samples["cohort"]):
    _COHORT_ALL.setdefault(_c, []).append(_s)


def cohort_samples_all(cohort):
    return list(_COHORT_ALL.get(cohort, []))


GBRS_COHORTS = [c for c in sorted(set(samples["cohort"])) if geno_source(c) == "gbrs"]
BXD_COHORTS = [c for c in sorted(set(samples["cohort"])) if geno_source(c) == "bxd_geno"]


def _alt(xs, none):
    return "|".join(re.escape(x) for x in xs) or none


rule genome_haplotypes_gbrs:
    """Average GBRS founder probabilities over the samples of each genome
    (all tissues of a DO animal; all animals of a CC line)."""
    input:
        exports=lambda wc: expand(
            "results/genotypes/gbrs/{s}.founder_probs.tsv", s=cohort_samples_all(wc.cohort)
        ),
        grid=os.path.join(GENO.get("gbrs", {}).get("data_dir", "gbrs"), "ref.genome_grid.GRCm39.tsv"),
        fai=f"results/refs/{COMMON}/genome.fa.fai",
    output:
        alleleprobs="results/genotypes/{cohort}/alleleprobs.tsv.gz",
        haplotypes="results/genotypes/{cohort}/haplotypes.tsv",
    params:
        units=lambda wc: [samples.loc[s, "genome"] for s in cohort_samples_all(wc.cohort)],
        breakpoint_gap=BREAKPOINT_GAP,
        # CC lines are inbred: a 50/50 founder mix there is GBRS noise (allelic
        # imbalance, paralogs), not heterozygosity, so call homozygous blocks
        # only and leave the rest as uncallable gaps (#24).
        allow_het=lambda wc: cohort_mode(wc.cohort) != "cc"
        or bool(GENO.get("gbrs", {}).get("cc_het", False)),
    wildcard_constraints:
        cohort=_alt(GBRS_COHORTS, "NO_GBRS_COHORT"),
    log:
        "logs/genotypes/{cohort}/combine.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/combine_gbrs.py"


rule genome_haplotypes_bxd:
    """BXD line haplotypes from the standard GeneNetwork genotypes."""
    input:
        geno=GENO.get("bxd", {}).get("geno", "BXD.geno"),
        chain=GENO.get("bxd", {}).get("chain", []) if GENO.get("bxd", {}).get("lift") else [],
        fai=f"results/refs/{COMMON}/genome.fa.fai",
    output:
        alleleprobs="results/genotypes/{cohort}/alleleprobs.tsv.gz",
        haplotypes="results/genotypes/{cohort}/haplotypes.tsv",
    params:
        units=lambda wc: sorted({samples.loc[s, "genome"] for s in cohort_samples_all(wc.cohort)}),
        pos_column=GENO.get("bxd", {}).get("pos_column", ""),
        fixed=GENO.get("bxd", {}).get("fixed_lines", {}) or {},
        lift=bool(GENO.get("bxd", {}).get("lift", False)),
        breakpoint_gap=BREAKPOINT_GAP,
    wildcard_constraints:
        cohort=_alt(BXD_COHORTS, "NO_BXD_COHORT"),
    log:
        "logs/genotypes/{cohort}/bxd.log",
    conda:
        "../envs/crossmap.yaml"
    script:
        "../scripts/bxd_haplotypes.py"


rule genome_germline:
    """Germline SNV genotypes of every genome in a cohort (one VCF column
    per genome) from its founder haplotypes and the founder SNPs."""
    input:
        haplotypes="results/genotypes/{cohort}/haplotypes.tsv",
        founder_vcf="results/genotypes/founder_snps.vcf.gz",
        csi="results/genotypes/founder_snps.vcf.gz.csi",
    output:
        vcf=temp("results/genotypes/{cohort}/germline.unsorted.vcf"),
    params:
        founders=lambda wc: GENO["founders"][geno_source(wc.cohort)],
    resources:
        mem_mb=8000,
        runtime=480,
    log:
        "logs/genotypes/{cohort}/germline.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/founder_germline.py"


rule genome_germline_index:
    input:
        "results/genotypes/{cohort}/germline.unsorted.vcf",
    output:
        vcf="results/genotypes/{cohort}/germline.vcf.gz",
        tbi="results/genotypes/{cohort}/germline.vcf.gz.tbi",
        sites="results/genotypes/{cohort}/germline_sites.tsv.gz",
    log:
        "logs/genotypes/{cohort}/germline_index.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        bcftools sort {input} -Oz -o {output.vcf} 2> {log}
        bcftools index -t {output.vcf} 2>> {log}
        # gt: het sites (alt allele in alt) are the known hets the germline-het
        # test fits its allele-balance model on; hom = hom-alt
        ( printf 'genome\tchrom\tpos\talt\tgt\n'
          bcftools query -i 'GT="het"' -f '[%SAMPLE\t%CHROM\t%POS\t%ALT\thet\n]' {output.vcf}
          bcftools query -i 'GT="AA"' -f '[%SAMPLE\t%CHROM\t%POS\t%ALT\thom\n]' {output.vcf} ) \
          | gzip > {output.sites} 2>> {log}
        """


rule pseudo_fasta:
    """SNV-only pseudo-reference of one genome: its homozygous-alt germline
    SNVs written into the common reference (coordinates unchanged, so the
    common annotation, territory and callable bases apply as they are).
    Reads are aligned, piled up and called against it (common.smk call_fa);
    kept between runs unless genotypes.keep_pseudo is false."""
    input:
        fa=f"results/refs/{COMMON}/genome.fa",
        vcf=lambda wc: f"results/genotypes/{genome_cohort(wc.gid)}/germline.vcf.gz",
        tbi=lambda wc: f"results/genotypes/{genome_cohort(wc.gid)}/germline.vcf.gz.tbi",
    output:
        "results/pseudo/{gid}/genome.fa",
    log:
        "logs/pseudo/{gid}/consensus.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        # subset, then filter (see genome_het_vcf): otherwise a site hom-alt
        # in any unit is kept, and consensus writes this genome's own het
        # genotype there as an IUPAC code
        bcftools view -s {wildcards.gid} -Ou {input.vcf} 2> {log} \\
          | bcftools view -i 'GT="AA"' -Oz -o {output}.vcf.gz 2>> {log}
        bcftools index -t {output}.vcf.gz 2>> {log}
        echo "hom-alt SNVs: $(bcftools view -H {output}.vcf.gz | wc -l)" >> {log}
        bcftools consensus -f {input.fa} -s {wildcards.gid} {output}.vcf.gz > {output} 2>> {log}
        rm -f {output}.vcf.gz {output}.vcf.gz.tbi
        """


RNA_HOMALT = GENO.get("rna_homalt", {}) or {}


rule rna_homalt:
    """Hom-alt sites of one genome seen in its own RNA-seq but missing from
    the founder catalogue (#20), from the cohort pileup against the
    genome's pseudo-reference, pooled over the genome's samples."""
    input:
        counts=lambda wc: f"results/cohort/{COMMON}/{genome_cohort(wc.gid)}/counts.tsv.gz",
        fai=f"results/refs/{COMMON}/genome.fa.fai",
    output:
        vcf=temp("results/genotypes/genomes/{gid}.rna_homalt.vcf"),
        bed="results/genotypes/genomes/{gid}.rna_homalt.bed",
    params:
        samples=lambda wc: genome_samples(wc.gid),
        min_depth=RNA_HOMALT.get("min_depth", 10),
        min_af=RNA_HOMALT.get("min_af", 0.9),
        min_sample_depth=RNA_HOMALT.get("min_sample_depth", 3),
        min_sample_af=RNA_HOMALT.get("min_sample_af", 0.75),
    # streams the cohort pileup one site at a time (constant memory); time
    # follows the size of the cohort's counts table (~1 billion rows: ~30 min)
    resources:
        mem_mb=4000,
        runtime=240,
    log:
        "logs/genotypes/genomes/{gid}.rna_homalt.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/rna_homalt.py"


rule calling_fasta:
    """The pseudo-reference with the genome's RNA hom-alt sites patched in:
    Mutect2's reference (common.smk calling_fa). SNVs only, so coordinates
    and sequence dictionary are unchanged and the BAMs need no realignment."""
    input:
        fa="results/pseudo/{gid}/genome.fa",
        vcf="results/genotypes/genomes/{gid}.rna_homalt.vcf",
    output:
        pseudo_keep("results/pseudo/{gid}/calling.fa"),
    log:
        "logs/pseudo/{gid}/calling.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        bgzip -c {input.vcf} > {output}.vcf.gz 2> {log}
        bcftools index -t {output}.vcf.gz 2>> {log}
        echo "RNA hom-alt SNVs: $(bcftools view -H {output}.vcf.gz | wc -l)" >> {log}
        bcftools consensus -f {input.fa} {output}.vcf.gz > {output} 2>> {log}
        rm -f {output}.vcf.gz {output}.vcf.gz.tbi
        """


rule pseudo_faidx_dict:
    input:
        "results/pseudo/{gid}/{fa}.fa",
    output:
        fai=pseudo_keep("results/pseudo/{gid}/{fa}.fa.fai"),
        dict=pseudo_keep("results/pseudo/{gid}/{fa}.dict"),
    wildcard_constraints:
        fa="genome|calling",
    log:
        "logs/pseudo/{gid}/faidx_{fa}.log",
    conda:
        "../envs/tools.yaml"
    shell:
        "(samtools faidx {input} && samtools dict {input} -o {output.dict}) > {log} 2>&1"


rule pseudo_star_index:
    """STAR index of a pseudo-reference with the common annotation. Kept
    only until the genome's samples are aligned (temp)."""
    input:
        fa="results/pseudo/{gid}/genome.fa",
        gtf=f"results/refs/{COMMON}/annotation.gtf",
    output:
        temp(directory("results/pseudo/{gid}/star_index")),
    params:
        overhang=config["star"]["sjdb_overhang"],
        sa=config["star"]["genome_sa_index_nbases"],
    threads: 8
    resources:
        mem_mb=40000,
        runtime=240,
        # ~25 GB of disk each until the genome's samples are aligned; cap how
        # many exist at once with e.g. --resources pseudo_index=6
        pseudo_index=1,
    log:
        "logs/pseudo/{gid}/star_index.log",
    conda:
        "../envs/star.yaml"
    shell:
        """
        mkdir -p {output} {resources.tmpdir}
        rm -rf {resources.tmpdir}/star_index_pseudo_{wildcards.gid}
        GTF_ARGS=""
        if [ -s {input.gtf} ]; then
            GTF_ARGS="--sjdbGTFfile {input.gtf} --sjdbOverhang {params.overhang}"
        fi
        STAR --runMode genomeGenerate --runThreadN {threads} \
            --genomeDir {output} --genomeFastaFiles {input.fa} \
            --genomeSAindexNbases {params.sa} $GTF_ARGS \
            --outTmpDir {resources.tmpdir}/star_index_pseudo_{wildcards.gid} > {log} 2>&1
        """


rule genome_het_vcf:
    """Heterozygous germline SNVs of one genome, for STAR WASP."""
    input:
        vcf=lambda wc: f"results/genotypes/{genome_cohort(wc.gid)}/germline.vcf.gz",
        tbi=lambda wc: f"results/genotypes/{genome_cohort(wc.gid)}/germline.vcf.gz.tbi",
    output:
        "results/genotypes/genomes/{gid}.het.vcf",
    log:
        "logs/genotypes/genomes/{gid}.het.log",
    conda:
        "../envs/tools.yaml"
    # Subset to the genome first, then filter: in one `bcftools view -s ...
    # -i` call the filter is applied before subsetting, so a site het in ANY
    # unit of the cohort was kept, with this genome's own 0/0 or 1/1. STAR
    # skips those, and a genome without het sites of its own (parents, fully
    # inbred lines) then failed with "could not find any SNPs in VCF file".
    shell:
        """
        set -euo pipefail
        bcftools view -s {wildcards.gid} -Ou {input.vcf} 2> {log} \\
          | bcftools view -i 'GT="het"' -H 2>> {log} | cut -f1-10 > {output}
        """


INDEL_VCF = GENO.get("founder_indel_vcf", "")


rule founder_indels:
    """MGP founder indels on the exon territory (+/- 1 kb), restricted to the
    founder strains in use. Only made when genotypes.founder_indel_vcf is set.
    The MGP REL-2112 indel file leaves FILTER empty ('.'), so unfiltered
    records are kept too: masking errs on the side of more indels."""
    input:
        territory=f"results/refs/{COMMON}/territory.bed",
    output:
        vcf="results/genotypes/founder_indels.vcf.gz",
        csi="results/genotypes/founder_indels.vcf.gz.csi",
    params:
        url=INDEL_VCF,
        strains=lambda wc: ",".join(founder_strains_in_use()),
    resources:
        runtime=480,
        mem_mb=8000,
    log:
        "logs/genotypes/founder_indels.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        awk 'BEGIN{{OFS="\\t"}}{{s=$2-1000; if (s<0) s=0; print $1,s,$3+1000}}' {input.territory} \
          | sort -k1,1 -k2,2n | bedtools merge > {output.vcf}.regions.bed
        bcftools view -R {output.vcf}.regions.bed -s {params.strains} -v indels -f 'PASS,.' \
            '{params.url}' -Ou 2> {log} \
          | bcftools view -c 1 -Oz -o {output.vcf} 2>> {log}
        bcftools index {output.vcf} 2>> {log}
        rm -f {output.vcf}.regions.bed
        """


rule genome_mask:
    """Bases of one genome whose pseudo-reference cannot be trusted: no
    haplotype (breakpoint gaps, uncertain stretches) and founder indels it
    carries, +/- genotypes.indel_pad. Removed from callable bases
    (callable_final), so calls there fail not_callable and they leave the
    denominator."""
    input:
        haplotypes=lambda wc: f"results/genotypes/{genome_cohort(wc.gid)}/haplotypes.tsv",
        fai=f"results/refs/{COMMON}/genome.fa.fai",
        indels="results/genotypes/founder_indels.vcf.gz" if INDEL_VCF else [],
    output:
        bed="results/genotypes/genomes/{gid}.mask.bed",
    params:
        founders=lambda wc: GENO["founders"][geno_source(genome_cohort(wc.gid))],
        pad=GENO.get("indel_pad", 10),
    log:
        "logs/genotypes/genomes/{gid}.mask.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/genome_mask.py"
