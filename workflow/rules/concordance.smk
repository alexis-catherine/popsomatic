# Do calls on a strain's own assembly reappear when the same samples are
# aligned to the common reference? Own-assembly PASS calls are lifted to the
# common reference by flanking-sequence alignment and matched by sample,
# position and allele. A strain effect should survive both references.


rule concordance_lift:
    input:
        sites="results/calls/{ref}/{cohort}.pass.tsv",
        src_fa="results/refs/{ref}/genome.fa",
        src_fai="results/refs/{ref}/genome.fa.fai",
        mmi=f"results/refs/{COMMON}/genome.mmi",
        tgt_fa=f"results/refs/{COMMON}/genome.fa",
        tgt_fai=f"results/refs/{COMMON}/genome.fa.fai",
    output:
        "results/concordance/{ref}/{cohort}.lifted.tsv",
    params:
        flank=config["liftover"]["flank"],
        min_mapq=config["liftover"]["min_mapq"],
        fmt="calls",
    threads: 4
    resources:
        mem_mb=16000,
    log:
        "logs/concordance/{ref}/{cohort}.lift.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/liftover_by_flank.py"


rule concordance:
    input:
        own="results/calls/{ref}/{cohort}.pass.tsv",
        lifted="results/concordance/{ref}/{cohort}.lifted.tsv",
        common_calls=f"results/calls/{COMMON}/{{cohort}}.calls.tsv.gz",
    output:
        "results/concordance/{ref}/{cohort}.tsv",
    log:
        "logs/concordance/{ref}/{cohort}.log",
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/concordance.R"
