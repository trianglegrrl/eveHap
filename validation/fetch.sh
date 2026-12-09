#!/usr/bin/env bash
# fetch.sh DATASET URL [EXPECTED_CHECKSUM_TYPE:VALUE]
# Downloads URL into downloads/DATASET/, appends a row to MANIFEST.tsv:
# dataset, url, file, bytes, sha256, md5, last_modified, fetched_utc, published_checksum, check
set -euo pipefail
cd ~/evehap/a-valid14
dataset=$1 url=$2 published=${3:-}
mkdir -p "downloads/$dataset"
file="downloads/$dataset/$(basename "${url%%\?*}")"
[ -n "${4:-}" ] && file="downloads/$dataset/$4"
lm=$(curl -sIL --max-time 60 "$url" | tr -d '\r' | awk -F': ' 'tolower($1)=="last-modified"{v=$2} END{print v}')
curl -fsSL --retry 3 --max-time 3600 -o "$file.part" "$url"
mv "$file.part" "$file"
sha=$(sha256sum "$file" | cut -d' ' -f1)
md5=$(md5sum "$file" | cut -d' ' -f1)
check=none
if [ -n "$published" ]; then
  kind=${published%%:*} value=${published#*:}
  case $kind in
    sha256) [ "$sha" = "$value" ] && check=match || check=MISMATCH ;;
    md5) [ "$md5" = "$value" ] && check=match || check=MISMATCH ;;
  esac
fi
[ -f MANIFEST.tsv ] || printf 'dataset\turl\tfile\tbytes\tsha256\tmd5\tlast_modified\tfetched_utc\tpublished_checksum\tcheck\n' > MANIFEST.tsv
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$dataset" "$url" "$file" "$(stat -c %s "$file")" "$sha" "$md5" "$lm" "$(date -u +%FT%TZ)" "${published:-}" "$check" >> MANIFEST.tsv
echo "$file $check"
[ "$check" != MISMATCH ]
