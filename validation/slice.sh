#!/usr/bin/env bash
# slice.sh LIST OUTDIR REGION JOBS
# LIST: tab-separated lines "sample<TAB>cram_url<TAB>published_cram_md5". Writes OUTDIR/<sample>.bam
# (+ .bai) holding only REGION, fetched remotely through the CRAM's .crai, and appends
# "sample, url, crai_url, crai_sha256, bam_bytes, bam_sha256, seconds, status" to OUTDIR/slices.tsv.
set -uo pipefail
list=$1 out=$2 region=$3 jobs=$4
mkdir -p "$out"
export REF_CACHE=$HOME/evehap/a-valid14/work/refcache/%2s/%2s/%s
export out region
one() {
  sample=$1 url=$2
  [ -s "$out/$sample.bam.bai" ] && return 0
  start=$(date +%s)
  crai="$out/$sample.crai"
  status=failed
  for attempt in 1 2 3 4; do
    if timeout 300 curl -fsSL --retry 3 -o "$crai" "$url.crai" \
       && timeout 900 samtools view -b -o "$out/$sample.bam.part" -X "$url" "$crai" "$region" \
       && mv "$out/$sample.bam.part" "$out/$sample.bam" && samtools index "$out/$sample.bam"; then
      status=ok; break
    fi
    # The server refuses connections when busy: wait and try again
    rm -f "$out/$sample.bam.part"; sleep $((attempt * 60))
  done
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$url" "$url.crai" \
    "$(sha256sum "$crai" 2>/dev/null | cut -d' ' -f1)" "$(stat -c %s "$out/$sample.bam" 2>/dev/null)" \
    "$(sha256sum "$out/$sample.bam" 2>/dev/null | cut -d' ' -f1)" "$(( $(date +%s) - start ))" "$status" \
    >> "$out/slices.tsv"
  rm -f "$crai"
}
export -f one
cut -f1,2 "$list" | xargs -P "$jobs" -L 1 bash -c 'one "$0" "$1"'
echo DONE
