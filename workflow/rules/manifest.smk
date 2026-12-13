# Resolved sample sheet (mode -> cohort and references) and a run manifest
# mapping each sample x reference to its cohort and main outputs.

localrules:
    resolved_samples,
    manifest,


rule resolved_samples:
    input:
        config["samples"],
        config["units"],
    output:
        "results/samples.resolved.tsv",
    run:
        cols = ["sample", "animal", "line", "mode", "tissue", "sex", "diet", "population", "cohort", "refs", "genome"]
        samples[cols].to_csv(output[0], sep="\t", index=False)


rule manifest:
    input:
        "results/samples.resolved.tsv",
    output:
        "results/manifest.tsv",
    run:
        rows = []
        for s in samples.index:
            for r in references_for(s):
                rows.append(
                    dict(
                        sample=s,
                        animal=samples.loc[s, "animal"],
                        line=samples.loc[s, "line"],
                        mode=samples.loc[s, "mode"],
                        tissue=samples.loc[s, "tissue"],
                        ref=r,
                        ref_role="own" if r == own_reference(s) else "common",
                        cohort=samples.loc[s, "cohort"],
                        units=",".join(sample_units(s)),
                        bam=f"results/bam/{r}/{s}.bam",
                        callable=f"results/callable/{r}/{s}.summary.tsv",
                        mutect2=f"results/mutect2/{r}/{s}.filtered.vcf.gz",
                        calls=f"results/calls/{r}/{samples.loc[s, 'cohort']}.calls.tsv.gz",
                    )
                )
        pd.DataFrame(rows).to_csv(output[0], sep="\t", index=False)
