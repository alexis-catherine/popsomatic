"""Write GRCm39 transcript IDs that are annotated in every reference in use."""
import sys
sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from _gtf import read_gtf, parent_id

sets = []
log = open(snakemake.log[0], "w")  # noqa: F821
for ref, gtf in zip(snakemake.params.refs, snakemake.input.gtfs):  # noqa: F821
    ids = {parent_id(a) for *_, a in read_gtf(gtf, {"transcript"})}
    ids.discard("")
    print(f"{ref}: {len(ids)} parent transcripts", file=log)
    if ids:
        sets.append(ids)
    else:
        print(f"{ref}: no annotation, ignored for the shared territory", file=log)
shared = set.intersection(*sets) if sets else set()
print(f"shared: {len(shared)}", file=log)
with open(snakemake.output[0], "w") as out:  # noqa: F821
    for t in sorted(shared):
        out.write(t + "\n")
