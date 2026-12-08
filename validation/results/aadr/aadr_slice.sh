#!/usr/bin/env bash
# aadr_slice.sh RANKED OUTDIR WANTED CAP_BYTES
# Walks RANKED (aadr_select.py) in order until WANTED individuals are sliced or about CAP_BYTES
# are fetched. For each BAM the header is read remotely; the contig named MT, chrM, chrMT, M,
# NC_012920.1 or rCRS with length 16,569 (rCRS) is sliced remotely through the .bai. A BAM with
# none is skipped and recorded. OUTDIR/slices.tsv: individual, bam_url, contig, slice_bytes,
# slice_sha256, bai_bytes, status. The bytes fetched are estimated as the slice plus the .bai.
set -uo pipefail
ranked=$1 out=$2 wanted=$3 cap=$4
mkdir -p "$out"
[ -f "$out/slices.tsv" ] || printf 'individual\tbam_url\tcontig\tslice_bytes\tslice_sha256\tbai_bytes\tstatus\n' > "$out/slices.tsv"
fetched=0 ok=0
while IFS=$'\t' read -r individual _ _ _ _ _ _ _ _ url _ _ bai _; do
  [ "$individual" = individual ] && continue
  [ $ok -ge "$wanted" ] || [ $fetched -ge "$cap" ] && break
  record() { printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$individual" "$url" "$1" "$2" "$3" "$4" "$5" >> "$out/slices.tsv"; }
  contig=""
  for attempt in 1 2 3; do
    header=$(timeout 120 samtools view -H "$url" 2>/dev/null) && break
    sleep $((attempt * 30))
  done
  for name in MT chrM chrMT M NC_012920.1 rCRS; do
    if grep -qP "^@SQ\tSN:$name\tLN:16569(\t|$)" <<< "$header"; then contig=$name; break; fi
  done
  if [ -z "$header" ]; then record "" "" "" "" "header-unreadable"; continue; fi
  if [ -z "$contig" ]; then record "" "" "" "" "no-rcrs-contig"; continue; fi
  timeout 300 curl -fsSL --retry 3 -o "$out/$individual.remote.bai" "$bai" || { record "$contig" "" "" "" "bai-failed"; continue; }
  baibytes=$(stat -c %s "$out/$individual.remote.bai")
  if timeout 1800 samtools view -b -o "$out/$individual.bam.part" -X "$url" "$out/$individual.remote.bai" "$contig" \
     && mv "$out/$individual.bam.part" "$out/$individual.bam" && samtools index "$out/$individual.bam"; then
    bytes=$(stat -c %s "$out/$individual.bam")
    record "$contig" "$bytes" "$(sha256sum "$out/$individual.bam" | cut -d' ' -f1)" "$baibytes" ok
    ok=$((ok + 1)); fetched=$((fetched + bytes + baibytes))
  else
    rm -f "$out/$individual.bam.part"; record "$contig" "" "" "$baibytes" "slice-failed"
  fi
  rm -f "$out/$individual.remote.bai"
done < "$ranked"
echo "ok=$ok fetched=$fetched"
echo DONE
