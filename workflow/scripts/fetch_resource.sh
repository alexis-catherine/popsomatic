#!/usr/bin/env bash
# Fetch a URL or copy a local file to $2, decompressing gzip/bgzip if needed.
set -euo pipefail
src="$1"; out="$2"
tmp="${out}.part"
mkdir -p "$(dirname "$out")"
if [[ "$src" =~ ^(https?|ftp):// ]]; then
    curl -fsSL --retry 5 --retry-delay 10 "$src" -o "$tmp"
else
    cp "$src" "$tmp"
fi
if gzip -t "$tmp" 2>/dev/null; then
    gzip -dc "$tmp" > "$out"
    rm -f "$tmp"
else
    mv "$tmp" "$out"
fi
echo "fetched $src -> $out"
