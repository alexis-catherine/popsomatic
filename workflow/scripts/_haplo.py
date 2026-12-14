"""Shared helpers for founder haplotypes: grid parsing and block calls."""
import gzip


def open_any(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def read_grid(path):
    """GBRS genome grid -> {marker: (chrom, pos_bp, cM)}. Column names are
    detected (marker first; chr/chrom; pos/bp/position; cM). Mb positions
    (max < 1e4) are converted to bp."""
    with open_any(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        low = [h.lower() for h in header]

        def find(*keys):
            for k in keys:
                for i, h in enumerate(low):
                    if h == k or h.startswith(k):
                        return i
            return None
        ci = find("chr", "chrom", "chromosome")
        pi = find("pos", "bp", "position", "mb")
        mi = find("cm")
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    if ci is None or pi is None:
        raise ValueError(f"cannot find chromosome/position columns in {path}: {header}")
    pos = [float(r[pi]) for r in rows]
    scale = 1e6 if max(pos) < 1e4 else 1.0
    return {r[0]: (r[ci].replace("chr", ""), int(float(r[pi]) * scale),
                   float(r[mi]) if mi is not None and r[mi] not in ("", "NA") else None)
            for r in rows}


def call_haplotypes(probs, hom=0.75, het=0.3, allow_het=True):
    """Allele probabilities (list of founder probs) -> (i, j) founder indices,
    or None when uncertain. allow_het=False (inbred lines such as CC) returns
    only homozygous calls; anything else is uncertain, so it becomes a gap."""
    order = sorted(range(len(probs)), key=lambda k: -probs[k])
    a, b = order[0], order[1]
    if probs[a] >= hom:
        return (a, a)
    if allow_het and probs[a] >= het and probs[b] >= het:
        return (min(a, b), max(a, b))  # unordered, so a het call never flips at a marker
    return None


def blocks_from_markers(markers, chrom_len, gap=True):
    """markers: sorted list of (pos, call) on one chromosome. Returns blocks
    (start, end, call); uncertain (None) markers are skipped.

    Where two neighbouring markers differ, the breakpoint lies somewhere
    between them. gap=True (default) leaves that interval out of both blocks,
    so the genome has no haplotype there: it is not patched into the
    pseudo-reference and genome_mask removes it from callable bases.
    gap=False puts the boundary at the midpoint (the old behaviour), which
    patches the wrong founder's alleles into up to half a marker interval."""
    ms = [(p, c) for p, c in markers if c is not None]
    if not ms:
        return []
    out = []
    start, cur = 0, ms[0][1]
    for (p0, c0), (p1, c1) in zip(ms, ms[1:]):
        if c1 != cur:
            if gap:
                out.append((start, p0, cur))
                start = p1 - 1
            else:
                mid = (p0 + p1) // 2
                out.append((start, mid, cur))
                start = mid
            cur = c1
    out.append((start, chrom_len, cur))
    return out
