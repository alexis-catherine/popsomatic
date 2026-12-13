# Download FASTQs from SRA for units that give an `srr` accession.
# One job per run, so with --slurm-array-jobs these become one array.


rule fetch_sra:
    output:
        r1="results/fastq/{sample}/{unit}_R1.fastq.gz",
        r2="results/fastq/{sample}/{unit}_R2.fastq.gz",
    params:
        srr=lambda wc: unit_row(wc.sample, wc.unit)["srr"],
        outdir=lambda wc: f"results/fastq/{wc.sample}",
    threads: 6
    resources:
        mem_mb=8000,
        runtime=360,
    log:
        "logs/fetch/{sample}/{unit}.log",
    conda:
        "../envs/sra.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/sra_{wildcards.sample}_{wildcards.unit}
        mkdir -p $tmp {params.outdir}
        prefetch --max-size u -O $tmp {params.srr} > {log} 2>&1
        vdb-validate $tmp/{params.srr} >> {log} 2>&1
        fasterq-dump --split-3 -e {threads} -t $tmp -O $tmp $tmp/{params.srr} >> {log} 2>&1
        if [ -f $tmp/{params.srr}_1.fastq ]; then
            pigz -p {threads} -c $tmp/{params.srr}_1.fastq > {output.r1}
            pigz -p {threads} -c $tmp/{params.srr}_2.fastq > {output.r2}
        else
            pigz -p {threads} -c $tmp/{params.srr}.fastq > {output.r1}
            : | gzip > {output.r2}
        fi
        rm -rf $tmp
        """
