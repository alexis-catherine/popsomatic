"""Minimal GTF reader shared by the territory scripts (no dependencies)."""
import re

_ATTR = re.compile(r'(\S+) "([^"]*)"')


def read_gtf(path, features=None):
    """Yield (chrom, start0, end, strand, feature, attrs) for each record."""
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if features and f[2] not in features:
                continue
            attrs = dict(_ATTR.findall(f[8]))
            yield f[0], int(f[3]) - 1, int(f[4]), f[6], f[2], attrs


def parent_id(attrs):
    """GRCm39 transcript a record descends from: the projection parent for
    Ensembl strain annotations, otherwise the transcript itself."""
    p = attrs.get("projection_parent_transcript", "")
    tid = p if p else attrs.get("transcript_id", "")
    return tid.split(".")[0]
