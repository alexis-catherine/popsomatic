# Download FASTQs from SRA for units that give an `srr` accession.
# One job per run, so with --slurm-array-jobs these become one array.


FETCH = config.get("fetch", {}) or {}
_fq = (lambda f: f) if FETCH.get("keep_fastq", True) else temp


rule fetch_sra:
    """fetch.keep_fastq: false makes the FASTQs temporary (deleted once the
    sample is aligned), for runs larger than the scratch quota. Each job
    takes one `sra_downloads` resource, so `--resources sra_downloads=8`
    caps parallel downloads without capping other jobs."""
    output:
        r1=_fq("results/fastq/{sample}/{unit}_R1.fastq.gz"),
        r2=_fq("results/fastq/{sample}/{unit}_R2.fastq.gz"),
    params:
        srr=lambda wc: unit_row(wc.sample, wc.unit)["srr"],
        outdir=lambda wc: f"results/fastq/{wc.sample}",
    threads: 6
    resources:
        # fasterq-dump on a ~50M-pair library peaked at the old 8 GB limit and
        # was killed silently (CHPC liver run, Dec 2026); retry adds 16 GB.
        mem_mb=lambda wc, attempt: 24000 + 16000 * (attempt - 1),
        runtime=720,
        sra_downloads=1,
    log:
        "logs/fetch/{sample}/{unit}.log",
    conda:
        "../envs/sra.yaml"
    shell:
        """
        set -euo pipefail
        tmp={resources.tmpdir}/sra_{wildcards.sample}_{wildcards.unit}
        rm -rf $tmp && mkdir -p $tmp {params.outdir}
        # NCBI's locator service (used by prefetch to find the file) has
        # outages; every public run is also mirrored at a fixed address on
        # AWS Open Data, so fall back to downloading the .sra from there.
        if ! prefetch --max-size u -O $tmp {params.srr} > {log} 2>&1; then
            echo "prefetch failed; downloading from the AWS Open Data mirror" >> {log}
            rm -rf $tmp/{params.srr} && mkdir -p $tmp/{params.srr}
            curl -fsSL --retry 5 --retry-delay 30 \
                -o $tmp/{params.srr}/{params.srr}.sra \
                https://sra-pub-run-odp.s3.amazonaws.com/sra/{params.srr}/{params.srr} >> {log} 2>&1
        fi
        vdb-validate $tmp/{params.srr} >> {log} 2>&1
        fasterq-dump --split-3 -e {threads} -t $tmp -O $tmp $tmp/{params.srr} >> {log} 2>&1
        if [ -f $tmp/{params.srr}_1.fastq ]; then
            pigz -p {threads} -c $tmp/{params.srr}_1.fastq > {output.r1} 2>> {log}
            pigz -p {threads} -c $tmp/{params.srr}_2.fastq > {output.r2} 2>> {log}
        else
            pigz -p {threads} -c $tmp/{params.srr}.fastq > {output.r1} 2>> {log}
            : | gzip > {output.r2}
        fi
        rm -rf $tmp
        """
