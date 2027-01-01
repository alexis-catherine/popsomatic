# Read-level support and the final artifact filters.
#
# read_support (per sample): recount every candidate call from either caller
# with bases within reads.end_mask bp of a read end or splice junction
# removed, mates counted once, and reference trinucleotide context.
#
# filter_calls (per cohort, R): joins both callers with the count matrix and
# applies the recurrence, cross-tissue, VAF, strand, editing and region
# filters, then writes calls, per-sample burden and spectra.


rule infer_strandedness:
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        genes="results/refs/{ref}/genes.bed",
    output:
        "results/qc/{ref}/{sample}.strandedness.tsv",
    params:
        mapq=config["reads"]["min_mapq"],
        forced=config.get("library", {}).get("strandedness", "auto"),
    resources:
        runtime=60,
    log:
        "logs/qc/{ref}/{sample}.strandedness.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/infer_strandedness.py"


rule read_support:
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        fa=lambda wc: call_fa(wc.sample, wc.ref),
        fai=lambda wc: call_fai(wc.sample, wc.ref),
        mutect="results/mutect2/{ref}/{sample}.pass_snvs.tsv",
        strandedness="results/qc/{ref}/{sample}.strandedness.tsv",
        shearwater=lambda wc: shearwater_table(wc.ref, samples.loc[wc.sample, "cohort"]),
    output:
        "results/support/{ref}/{sample}.tsv",
    params:
        mapq=config["reads"]["min_mapq"],
        bq=config["reads"]["min_baseq"],
        end_mask=config["reads"]["end_mask"],
    resources:
        mem_mb=4000,
        runtime=120,
    log:
        "logs/support/{ref}/{sample}.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/read_support.py"


# Calls whose alt allele is germline in another strain (foreign_alleles:)
FOREIGN = config.get("foreign_alleles") or {}
FOREIGN_CAT = FOREIGN.get("catalogue") or {}
FOREIGN_OWN = FOREIGN.get("other_strains") or {}
FOREIGN_ANCHOR = FOREIGN.get("anchor", COMMON)


def foreign_others(ref, cohort):
    """(line, reference, cohort) of every other inbred line of the run, on the
    same reference where the line is analysed there, else on its own."""
    if not FOREIGN_OWN.get("enabled", False) or cohort_mode(cohort) != "inbred":
        return []
    own = set(samples.loc[samples["cohort"] == cohort, "line"])
    out = []
    for c in sorted({c for _, c in REF_COHORTS if c != cohort and cohort_mode(c) == "inbred"}):
        refs = [r for r, k in REF_COHORTS if k == c]
        r = ref if ref in refs else own_reference(cohort_samples(refs[0], c)[0])
        out += [(line, r, c) for line in sorted(set(samples.loc[samples["cohort"] == c, "line"]) - own)]
    return out


def foreign_other_inputs(wc):
    """Genome, index (another assembly only) and count matrix of each other line."""
    out = []
    for _, r, c in foreign_others(wc.ref, wc.cohort):
        out += [f"results/refs/{r}/genome.fa", f"results/refs/{r}/genome.fa.fai",
                f"results/cohort/{r}/{c}/counts.tsv.gz"]
        if r != wc.ref:
            out.append(f"results/refs/{r}/genome.mmi")
    return sorted(set(out))


def foreign_other_params(wc):
    return [
        {
            "line": line,
            "fa": f"results/refs/{r}/genome.fa",
            "mmi": None if r == wc.ref else f"results/refs/{r}/genome.mmi",
            "counts": f"results/cohort/{r}/{c}/counts.tsv.gz",
            "animals": {s: samples.loc[s, "animal"] for s in cohort_samples(r, c) if samples.loc[s, "line"] == line},
        }
        for line, r, c in foreign_others(wc.ref, wc.cohort)
    ]


def foreign_tables(kind):
    """filter_calls input: the hits or opportunity table, [] when nothing is on."""
    def get(wc):
        if not FOREIGN_CAT.get("enabled", False) and not foreign_others(wc.ref, wc.cohort):
            return []
        return f"results/calls/{wc.ref}/{wc.cohort}.foreign_{kind}.tsv"
    return get


rule foreign_alleles:
    """Candidate calls whose alt allele is germline in another strain, and the
    share of callable base-alleles this blocks."""
    input:
        support=lambda wc: expand("results/support/{{ref}}/{s}.tsv", s=cohort_samples(wc.ref, wc.cohort)),
        coverage="results/cohort/{ref}/{cohort}/animal_coverage.bed",
        src_fa="results/refs/{ref}/genome.fa",
        src_fai="results/refs/{ref}/genome.fa.fai",
        anchor_fa=f"results/refs/{FOREIGN_ANCHOR}/genome.fa",
        anchor_fai=f"results/refs/{FOREIGN_ANCHOR}/genome.fa.fai",
        anchor_mmi=lambda wc: [] if wc.ref == FOREIGN_ANCHOR else f"results/refs/{FOREIGN_ANCHOR}/genome.mmi",
        others=foreign_other_inputs,
    output:
        hits="results/calls/{ref}/{cohort}.foreign_alleles.tsv",
        opportunity="results/calls/{ref}/{cohort}.foreign_opportunity.tsv",
    params:
        catalogue=bool(FOREIGN_CAT.get("enabled", False)),
        vcf=FOREIGN_CAT.get("vcf") or GENO.get("founder_vcf", ""),
        strains=FOREIGN_CAT.get("strains", []),
        anchor=FOREIGN_ANCHOR,
        is_anchor=lambda wc: wc.ref == FOREIGN_ANCHOR,
        others=foreign_other_params,
        min_animals=FOREIGN_OWN.get("min_animals", 2),
        min_vaf=FOREIGN_OWN.get("min_vaf", 0.9),
        min_depth=FOREIGN_OWN.get("min_depth", 10),
        n_sample=FOREIGN.get("opportunity_sample", 100000),
        min_covered=config["pon"]["min_covered_animals"],
        flank=config["liftover"]["flank"],
        min_mapq=config["liftover"]["min_mapq"],
    threads: 4
    resources:
        # whole-genome minimap2 index, as in editing_sites_lift
        mem_mb=lambda wc, attempt: 32000 + 16000 * (attempt - 1),
        runtime=lambda wc, attempt: 720 * attempt,
    log:
        "logs/calls/{ref}/{cohort}.foreign_alleles.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/foreign_alleles.py"


# Calls that continue a run of identical bases (primary_set.homopolymer_run; 0 = off)
HOMOPOLYMER = int(PRIMARY.get("homopolymer_run") or 0)


rule homopolymer_opportunity:
    """Share of callable base-alleles that primary_set.homopolymer_run
    leaves out of the primary set."""
    input:
        coverage="results/cohort/{ref}/{cohort}/animal_coverage.bed",
        fa="results/refs/{ref}/genome.fa",
        fai="results/refs/{ref}/genome.fa.fai",
    output:
        "results/calls/{ref}/{cohort}.homopolymer_opportunity.tsv",
    params:
        min_run=HOMOPOLYMER,
        n_sample=FOREIGN.get("opportunity_sample", 100000),
        min_covered=config["pon"]["min_covered_animals"],
    resources:
        mem_mb=4000,
        runtime=120,
    log:
        "logs/calls/{ref}/{cohort}.homopolymer_opportunity.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/homopolymer_opportunity.py"


rule filter_calls:
    input:
        samples="results/samples.resolved.tsv",
        counts="results/cohort/{ref}/{cohort}/counts.tsv.gz",
        recurrence="results/cohort/{ref}/{cohort}/recurrence.tsv.gz",
        shearwater=lambda wc: shearwater_table(wc.ref, wc.cohort),
        mutect=lambda wc: expand(
            "results/mutect2/{{ref}}/{s}.pass_snvs.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
        support=lambda wc: expand("results/support/{{ref}}/{s}.tsv", s=cohort_samples(wc.ref, wc.cohort)),
        callable=lambda wc: expand(
            "results/callable/{{ref}}/{s}.summary.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
        callable_beds=lambda wc: expand(
            "results/callable/{{ref}}/{s}.bed", s=cohort_samples(wc.ref, wc.cohort)
        ),
        coverage="results/cohort/{ref}/{cohort}/animal_coverage.bed",
        foreign=foreign_tables("alleles"),
        foreign_opportunity=foreign_tables("opportunity"),
        homopolymer_opportunity=(
            "results/calls/{ref}/{cohort}.homopolymer_opportunity.tsv" if HOMOPOLYMER else []
        ),
        utr3="results/refs/{ref}/utr3.bed",
        # editing.c2u_bed[ref], else the known APOBEC1 sites (rules/apobec1.smk)
        c2u=known_c2u_bed,
        trinuc=lambda wc: expand(
            "results/callable/{{ref}}/{s}.trinuc.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
        strand_trinuc=lambda wc: expand(
            "results/callable/{{ref}}/{s}.strand_trinuc.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
        strandedness=lambda wc: expand(
            "results/qc/{{ref}}/{s}.strandedness.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
        germline=lambda wc: germline_sites_input(wc.ref, wc.cohort),
        genes="results/refs/{ref}/genes.bed",
        repeats="results/refs/{ref}/repeats.bed",
        exclude=lambda wc: [f"results/refs/{wc.ref}/exclude.bed", *ig_loci(wc.ref)],
        ibd="results/refs/{ref}/ibd_b6_territory.bed",
        editing=editing_sites,
        editing_index=lambda wc: expand(
            "results/editing/{{ref}}/{s}.index.tsv", s=cohort_samples(wc.ref, wc.cohort)
        ),
        exclude_samples=EXCLUDE_FILE,
    output:
        calls="results/calls/{ref}/{cohort}.calls.tsv.gz",
        editing="results/calls/{ref}/{cohort}.editing.tsv",
        sbs96="results/calls/{ref}/{cohort}.sbs96.tsv",
        passed="results/calls/{ref}/{cohort}.pass.tsv",
        burden="results/calls/{ref}/{cohort}.burden.tsv",
        spectrum="results/calls/{ref}/{cohort}.spectrum.tsv",
        spectrum_rates="results/calls/{ref}/{cohort}.spectrum_rates.tsv",
        mosaic="results/mosaic/{ref}/{cohort}.mosaic.tsv",
        mosaic_burden="results/mosaic/{ref}/{cohort}.burden.tsv",
        mosaic_spectrum="results/mosaic/{ref}/{cohort}.spectrum.tsv",
        mosaic_sharing="results/mosaic/{ref}/{cohort}.sharing.tsv",
        het_fit="results/calls/{ref}/{cohort}.het_fit.tsv",
    params:
        mode=lambda wc: cohort_mode(wc.cohort),
        mode_cfg=lambda wc: config["modes"][cohort_mode(wc.cohort)],
        pon_min_alt=config["pon"]["min_alt_reads"],
        pon_min_vaf=config["pon"]["min_vaf"],
        cross_min_alt=config["cross_tissue"]["min_alt_reads"],
        min_depth=config["callable"]["min_depth"],
        min_alt=config["filters"]["min_alt_reads"],
        min_alt_strand=config["filters"]["min_alt_per_strand"],
        layout=lambda wc: cohort_layout(wc.ref, wc.cohort),
        sw_fdr=config["shearwater"]["fdr"],
        apobec_flag_only=config["filters"].get("apobec_flag_only", True),
        ag_policy=config["editing"].get("ag_policy", "strand_aware"),
        artifact_window=config["editing"].get("artifact_cluster_window", 2000),
        min_covered_animals=config["pon"]["min_covered_animals"],
        mosaic=lambda wc: {
            "enabled": True, "min_alt_reads": config["cross_tissue"]["min_alt_reads"],
            "min_tissues": 2, "max_vaf": 0.35, "germline_vaf": [0.35, 0.65],
            "germline_frac": 0.8, "germ_layers": {}, **(config.get("mosaic") or {}),
        },
        # left out of the mosaic tables only; per-library tables keep every library
        excluded=EXCLUDED,
        sig_set=SIG_SET,
        primary=PRIMARY,
        germline_vaf_test=lambda wc: vaf_test(cohort_mode(wc.cohort)),
        het_test=HET_TEST,
    # reads cohort counts only at call / known het positions, but loads every
    # sample's callable BED, support table and calls
    resources:
        mem_mb=lambda wc, attempt: 32000 * attempt,
        runtime=lambda wc, attempt: 480 * attempt,
    log:
        "logs/calls/{ref}/{cohort}.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/filter_calls.R"


rule editing_index:
    """AEI-style editing index per sample: A:T>G:C mismatches over A+T
    coverage in repeats (SINE-rich) inside the sample's callable territory,
    with A:T>C:G mismatches as the noise baseline. editing.sine_bed can
    restrict it to SINE B1/B2 from a RepeatMasker table; otherwise all
    soft-masked repeats are used."""
    input:
        bam="results/bam/{ref}/{sample}.bam",
        bai="results/bam/{ref}/{sample}.bam.bai",
        # raw callable bases: the index must not depend on cohort size
        callable="results/callable/{ref}/{sample}.raw.bed",
        repeats=lambda wc: config["editing"].get("sine_bed", {}).get(wc.ref)
        or f"results/refs/{wc.ref}/repeats.bed",
        fa=lambda wc: call_fa(wc.sample, wc.ref),
        fai=lambda wc: call_fai(wc.sample, wc.ref),
    output:
        "results/editing/{ref}/{sample}.index.tsv",
    params:
        mpileup=MPILEUP,
    resources:
        mem_mb=4000,
        runtime=240,
    log:
        "logs/editing/{ref}/{sample}.log",
    conda:
        "../envs/tools.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/aei_{wildcards.ref}_{wildcards.sample}
        mkdir -p $tmp
        bedtools intersect -a {input.callable} -b {input.repeats} | sort -k1,1 -k2,2n | bedtools merge > $tmp/r.bed 2> {log}
        printf 'sample\\tAT_cov\\tAT_GC\\tAT_CG\\tAT_TA\\n' > {output}
        if [ ! -s $tmp/r.bed ]; then printf '{wildcards.sample}\\t0\\t0\\t0\\t0\\n' >> {output}; exit 0; fi
        bcftools mpileup -f {input.fa} -R $tmp/r.bed {params.mpileup} -Ou {input.bam} 2>> {log} \
          | bcftools query -f '%REF\\t%ALT\\t[%AD]\\n' 2>> {log} \
          | awk -v s={wildcards.sample} 'BEGIN{{OFS="\\t"; split("A:G T:C A:C T:G A:T T:A",x," ")}}
              {{ r=toupper($1); if (r!="A" && r!="T") next
                 n=split($2,al,","); split($3,ad,","); tot=ad[1]; for(i=1;i<=n;i++) tot+=ad[i+1]; cov+=tot
                 for(i=1;i<=n;i++) {{ a=al[i]; k=r":"a; c=ad[i+1]
                   if (k=="A:G"||k=="T:C") ag+=c; else if (k=="A:C"||k=="T:G") ac+=c; else if (k=="A:T"||k=="T:A") at+=c }} }}
              END {{ print s, cov+0, ag+0, ac+0, at+0 }}' >> {output}
        rm -rf $tmp
        """
