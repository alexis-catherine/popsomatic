"""SigProfilerExtractor on pooled catalogs, then SigProfilerAssignment
(decompose_fit) of the de novo signatures, decomposed into the signature
database (COSMIC for the genome build, plus folded RNA-SBS), to each sample.
Both read SBS96 matrices that the workflow has already rescaled from
callable-territory to genome trinucleotide context."""
import glob
import os
import shutil
import sys

# Both packages size their worker pools from multiprocessing.cpu_count() (the
# whole node, 128 cores on CHPC) unless told otherwise, and each worker can
# start its own BLAS/OpenMP threads: on a shared node that used the node's
# cores and ran the job out of memory. The pools get the job's threads
# (cpu= / assignment_cpu= below) and each worker one BLAS/OpenMP thread.
# Must be set before numpy/torch are imported.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"


def extract(sm):
    from SigProfilerExtractor import sigpro as sig
    sig.sigProfilerExtractor(
        "matrix", sm.params.outdir, sm.input.matrix,
        reference_genome=sm.params.genome, context_type="96",
        minimum_signatures=int(sm.params.min_sigs), maximum_signatures=int(sm.params.max_sigs),
        nmf_replicates=int(sm.params.nmf_replicates), cpu=sm.threads,
        assignment_cpu=sm.threads, make_decomposition_plots=False)
    hits = glob.glob(os.path.join(sm.params.outdir, "SBS96", "Suggested_Solution",
                                  "SBS96_De-Novo_Solution", "Signatures",
                                  "SBS96_De-Novo_Signatures.txt"))
    if not hits:
        sys.exit("SigProfilerExtractor produced no suggested de novo solution")
    shutil.copy(hits[0], sm.output.signatures)


def assign(sm):
    import pandas as pd
    from SigProfilerAssignment import Analyzer as Analyze
    # Samples with no primary calls (or a missing value from the genome
    # rescaling) give an all-zero or NaN column; SigProfilerAssignment then
    # divides by zero and stops with "cannot convert float NaN to integer".
    # Fit only samples with mutations and give the others zero activities.
    m = pd.read_csv(sm.input.matrix, sep="\t", index_col=0)
    m = m.apply(pd.to_numeric, errors="coerce").fillna(0)
    keep = [c for c in m.columns if m[c].sum() > 0]
    empty = [c for c in m.columns if c not in keep]
    print(f"{len(keep)} samples with mutations, {len(empty)} without (zero activities): "
          f"{', '.join(empty) if empty else '-'}")
    os.makedirs(sm.params.outdir, exist_ok=True)
    if not keep:
        sig = pd.read_csv(sm.input.signatures, sep="\t", index_col=0)
        out = pd.DataFrame(0, index=pd.Index(empty, name="Samples"), columns=sig.columns)
        out.to_csv(sm.output.activities, sep="\t")
        return
    fitted = os.path.join(sm.params.outdir, "input_samples_sbs96.tsv")
    m[keep].round().astype(int).to_csv(fitted, sep="\t")
    Analyze.decompose_fit(
        samples=fitted, output=sm.params.outdir, signatures=sm.input.signatures,
        signature_database=sm.input.database,
        input_type="matrix", context_type="96", genome_build=sm.params.genome,
        cosmic_version=float(sm.params.cosmic_version), make_plots=False,
        cpu=sm.threads)
    act = glob.glob(os.path.join(sm.params.outdir, "**", "*Activities*.txt"), recursive=True)
    act = ([a for a in act if a.endswith("Decompose_Solution_Activities.txt")]
           or [a for a in act if "Decompose_Solution" in a or "Assignment_Solution" in a] or act)
    if not act:
        sys.exit("SigProfilerAssignment produced no activities table")
    a = pd.read_csv(sorted(act)[0], sep="\t", index_col=0)
    if empty:
        z = pd.DataFrame(0, index=pd.Index(empty, name=a.index.name), columns=a.columns)
        a = pd.concat([a, z])
    a.to_csv(sm.output.activities, sep="\t")


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stdout = sys.stderr = lg
        {"extract": extract, "assign": assign}[sm.params.step](sm)
