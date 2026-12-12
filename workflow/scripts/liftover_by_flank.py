"""Lift point sites between assemblies by aligning their flanking sequence.

For each site, take +/- FLANK bp from the source FASTA, align with minimap2
(short-read preset) to the target, and keep the target base aligned to the
site when the alignment is primary, unique enough (MAPQ >= min_mapq) and the
site base itself is an aligned match. Used to place REDIportal editing sites
on strain assemblies and to compare calls across references.

fmt=bed   : input BED6 (strand flips on reverse hits); output BED6.
fmt=calls : input TSV with header incl. chrom, pos (1-based), ref, alt;
            output TSV with src_chrom, src_pos, chrom, pos, ref, alt,
            target_ref_base, strand and the other input columns.
"""
import gzip
import subprocess
import sys
import tempfile

import pysam

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def open_any(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_sites(path, fmt):
    rows, header = [], None
    with open_any(path) as fh:
        for i, line in enumerate(fh):
            f = line.rstrip("\n").split("\t")
            if not line.strip():
                continue
            if fmt == "calls":
                if header is None:
                    header = f
                    continue
                d = dict(zip(header, f))
                rows.append((d["chrom"], int(d["pos"]) - 1, d))
            else:
                rows.append((f[0], int(f[1]), f))
    return rows, header


def lift(rows, src_fa, mmi, flank, min_mapq, threads):
    fa = pysam.FastaFile(src_fa)
    lens = dict(zip(fa.references, fa.lengths))
    lifted = {}
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as q:
        for i, (c, p0, _) in enumerate(rows):
            if c not in lens:
                continue
            s, e = max(0, p0 - flank), min(lens[c], p0 + flank + 1)
            q.write(f">{i}_{p0 - s}\n{fa.fetch(c, s, e)}\n")
        qpath = q.name
    cmd = ["minimap2", "-a", "-x", "sr", "--secondary=no", "-t", str(threads), mmi, qpath]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=sys.stderr)
    with pysam.AlignmentFile(proc.stdout, "r") as sam:
        for aln in sam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            if aln.mapping_quality < min_mapq:
                continue
            idx, off = aln.query_name.split("_")
            idx, off = int(idx), int(off)
            qlen = aln.infer_read_length()
            qpos = (qlen - 1 - off) if aln.is_reverse else off
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if qp == qpos:
                    lifted[idx] = (aln.reference_name, rp, aln.is_reverse)
                    break
    if proc.wait() != 0:
        raise RuntimeError("minimap2 failed")
    return lifted


def main(sm):
    rows, header = read_sites(sm.input.sites, sm.params.fmt)
    tgt = pysam.FastaFile(sm.input.mmi[:-4] + ".fa") if sm.params.fmt == "calls" else None
    lifted = lift(rows, sm.input.src_fa, sm.input.mmi, int(sm.params.flank),
                  int(sm.params.min_mapq), sm.threads)
    n = 0
    with open(sm.output[0], "w") as out:
        if sm.params.fmt == "calls":
            extra = [h for h in header if h not in ("chrom", "pos", "ref", "alt")]
            out.write("\t".join(["src_chrom", "src_pos", "chrom", "pos", "ref", "alt",
                                 "target_ref_base", "strand"] + extra) + "\n")
        for i, (c, p0, rec) in enumerate(rows):
            if i not in lifted:
                continue
            tc, tp, rev = lifted[i]
            n += 1
            if sm.params.fmt == "bed":
                f = list(rec) + ["."] * (6 - len(rec))
                strand = f[5]
                if rev and strand in "+-":
                    strand = "-" if strand == "+" else "+"
                out.write("\t".join([tc, str(tp), str(tp + 1), f[3], f[4], strand]) + "\n")
            else:
                ref, alt = rec["ref"], rec["alt"]
                if rev:
                    ref, alt = ref.translate(COMP), alt.translate(COMP)
                tbase = tgt.fetch(tc, tp, tp + 1).upper()
                out.write("\t".join([c, str(p0 + 1), tc, str(tp + 1), ref, alt, tbase,
                                     "-" if rev else "+"] + [rec[h] for h in extra]) + "\n")
    print(f"lifted {n} of {len(rows)} sites", file=sys.stderr)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stderr = lg
        main(sm)
