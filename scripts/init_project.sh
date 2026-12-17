#!/usr/bin/env bash
# Set up a new popsomatic project folder, separate from the code.
#
#   bash /path/to/popsomatic/scripts/init_project.sh my_project
#
# Creates:
#   my_project/config/config.yaml   copy of the default configuration, to edit
#   my_project/config/samples.tsv   empty sample sheet (header only)
#   my_project/config/units.tsv     empty unit sheet (header only)
#   my_project/profiles/local/      profile for one machine
#   my_project/profiles/slurm/      profile for a SLURM cluster (fill in EDIT_*)
#   my_project/run.sh               runs this copy of the workflow from the folder
#
# Nothing in the code folder is changed, so one clone (ideally a tagged
# release) can serve many projects, and `git pull` there never touches a
# project's configuration.
set -euo pipefail

if [[ $# -ne 1 || $1 == -h || $1 == --help ]]; then
    sed -n '2,17p' "$0" | sed 's/^# \{0,1\}//'
    exit $(( $# == 1 ? 0 : 1 ))
fi

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
dest=$1

if [[ -e $dest/config/config.yaml ]]; then
    echo "error: $dest/config/config.yaml already exists; not overwriting" >&2
    exit 1
fi

mkdir -p "$dest/config" "$dest/profiles"
cp "$repo/config/config.yaml" "$dest/config/config.yaml"
printf 'sample\tanimal\tline\tmode\ttissue\tsex\tdiet\tpopulation\n' > "$dest/config/samples.tsv"
printf 'sample\tunit\tlayout\tsrr\tfq1\tfq2\n' > "$dest/config/units.tsv"
cp -r "$repo/profiles/local" "$repo/profiles/slurm" "$dest/profiles/"

version=$(git -C "$repo" describe --tags --always 2>/dev/null || echo unknown)
cat > "$dest/run.sh" <<EOF
#!/usr/bin/env bash
# Run popsomatic ($version, $repo) on this project.
# Arguments are passed to Snakemake, e.g.
#   ./run.sh -n                              # dry run: list the jobs
#   ./run.sh --profile profiles/local -c 8   # run on this machine
#   ./run.sh --profile profiles/slurm        # submit to SLURM
set -euo pipefail
cd "\$(dirname "\${BASH_SOURCE[0]}")"
exec snakemake -s "$repo/workflow/Snakefile" "\$@"
EOF
chmod +x "$dest/run.sh"

cat <<EOF
Created $dest (workflow $version at $repo).
Next:
  1. Fill $dest/config/samples.tsv and units.tsv (see the docs: Sample and unit sheets).
  2. Edit $dest/config/config.yaml: references, line_reference, modes.
  3. cd $dest && ./run.sh -n
EOF
