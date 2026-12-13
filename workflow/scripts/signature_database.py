"""Signature database for SigProfilerAssignment: the COSMIC SBS table bundled
with SigProfilerAssignment for signatures.genome / cosmic_version, plus the
COSMIC RNA-SBS signatures (192 RNA-strand channels) folded to SBS96 as
nuisance signatures, when signatures.rna_sbs is set."""
import os
import sys

import pandas as pd

COMP = str.maketrans("ACGT", "TGCA")


def fold_rna(path):
    rna = pd.read_csv(path, sep="\t")
    if not isinstance(rna.index, pd.RangeIndex):  # R-style table: row names, header one short
        rna = rna.reset_index()
    ch = rna.iloc[:, 0].astype(str)
    if len(ch) != 192 or not ch.str.match(r"^[ACGT]\[[ACGT]>[ACGT]\][ACGT]$").all():
        sys.exit(f"{path}: expected 192 RNA channels like A[A>G]C in the first column")

    def to96(c):
        x, r, a, y = c[0], c[2], c[4], c[6]
        if r in "AG":
            return f"{y.translate(COMP)}[{r.translate(COMP)}>{a.translate(COMP)}]{x.translate(COMP)}"
        return c

    d = rna.iloc[:, 1:].copy()
    d.index = ch.map(to96)
    d = d.groupby(level=0).sum()
    d = d / d.sum(axis=0)
    d.columns = [c if str(c).startswith("RNA") else f"RNA-SBS{c}" for c in d.columns]
    return d


def main(sm):
    import SigProfilerAssignment
    base = os.path.join(os.path.dirname(SigProfilerAssignment.__file__), "data", "Reference_Signatures",
                        sm.params.genome)
    v = sm.params.cosmic_version
    v = str(int(v)) if float(v).is_integer() else str(v)
    path = os.path.join(base, f"COSMIC_v{v}_SBS_{sm.params.genome}.txt")
    if not os.path.exists(path):
        sys.exit(f"no bundled COSMIC table {path}")
    db = pd.read_csv(path, sep="\t", index_col=0)
    print(f"COSMIC: {path} ({db.shape[1]} signatures)", file=sys.stderr)
    if sm.input.rna:
        rna = fold_rna(sm.input.rna).reindex(db.index).fillna(0)
        db = pd.concat([db, rna], axis=1)
        print(f"added {rna.shape[1]} RNA-SBS nuisance signatures (folded to SBS96)", file=sys.stderr)
    db.index.name = "Type"
    db.to_csv(sm.output[0], sep="\t")


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stderr = lg
        main(sm)
