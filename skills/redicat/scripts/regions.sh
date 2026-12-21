#!/bin/sh
# Download only the requested hg38 mask. Never replace a mismatched local file.
set -eu
case ${1-} in
  ag) name=DFAM_gnomad_exclude.hg38.bed.gz
      sha=4c8c6bc920e5671f87b9ffcf100bb214f04def451ca21137add2f26338ff71e0 ;;
  ct|cu) name=gnomad.v4.1.common_variant.hg38.bed.gz
         sha=58076223e7f67a7cd50c095f545947d9c07281f38f6430cf9d32a57bb5b401c1 ;;
  *) echo 'Usage: sh regions.sh ag|ct|cu [directory]' >&2; exit 2 ;;
esac
base=https://github.com/aStudyingTurtle/redicat/releases/download/regions-hg38-v1
dir=${2:-regions}
dest=$dir/$name

verify() {
    if command -v sha256sum >/dev/null; then
        digest=$(sha256sum < "$1")
    else
        digest=$(shasum -a 256 < "$1")
    fi
    if [ "${digest%% *}" != "$sha" ]; then
        echo "SHA256 mismatch for $1. Check the release and file version." >&2
        exit 1
    fi
    gzip -t "$1"
}

if [ -f "$dest" ]; then
    verify "$dest"
else
    mkdir -p "$dir"
    tmp=$(mktemp "$dir/.$name.XXXXXX")
    trap 'rm -f "$tmp"' EXIT
    trap 'exit 1' INT TERM HUP
    curl -fLsS --retry 2 "$base/$name" -o "$tmp"
    verify "$tmp"
    ln "$tmp" "$dest"
fi
printf '%s\n' "$dest"
