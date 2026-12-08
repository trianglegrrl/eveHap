#!/usr/bin/env bash
# (b) AADR: eveHap on remotely sliced mtDNA reads of up to 100 ancient individuals against the
# haplogroups AADR v66.p1 lists (published or automatically called; not ground truth). Every
# individual without and with --damage-filter; the filter's library type follows the AADR
# library type (single-stranded for "ss", double-stranded otherwise).
set -euo pipefail
A=~/evehap/a-valid14
W=$A/work/aadr
R=$A/results/aadr
SRC=$A/src-a4a6dff
COMMIT=a4a6dff49aadc2b56147a2ccd96b966f5d6eabca
mkdir -p "$R"
awk -F'\t' 'NR>1 && $7=="ok"{print $1}' "$W/bams/slices.tsv" | sort -u > "$W/sliced"
# Expected haplogroups and library kinds of the sliced individuals, from ranked.tsv
awk -F'\t' 'NR==FNR{keep[$1]=1; next} FNR==1{print "SampleID\tHaplogroup\tLibraryKind\tLibraryType"; next}
  ($1 in keep){print $1 "\t" $7 "\t" $5 "\t" $4}' "$W/sliced" "$W/ranked.tsv" > "$W/expected.tsv"
all=(); ss=(); ds=()
while IFS=$'\t' read -r s _ kind _; do
  [ "$s" = SampleID ] && continue
  all+=("$W/bams/$s.bam")
  if [ "$kind" = ss ]; then ss+=("$W/bams/$s.bam"); else ds+=("$W/bams/$s.bam"); fi
done < "$W/expected.tsv"
SOURCE="AADR v66.p1 (Dataverse doi:10.7910/DVN/FFIDCW) column 'mtDNA haplogroup if >2x or published': published or automatically called haplogroups, mostly in PhyloTree Build 17 names; agreement, not accuracy"
cd "$SRC"
run() {  # out tree inputs... -- extra
  local out=$1 tree=$2; shift 2
  "$A/venv/bin/python" -m validation.run_validation "$@" --expected "$W/expected.tsv" \
    --expected-source "$SOURCE" --tree-type "$tree" --workers 14 --source-commit $COMMIT \
    -o "$R/$out" "${extra[@]}"
}
for t in rsrs rcrs; do
  echo "evehap $t plain $(date -u +%FT%TZ)"
  extra=(); run "bam.$t.json" $t "${all[@]}"
  echo "evehap $t damage-filter ds $(date -u +%FT%TZ)"
  extra=(-- --damage-filter --library-type double-stranded); run "bam.$t.damage-filter.ds.json" $t "${ds[@]}"
  if [ ${#ss[@]} -gt 0 ]; then
    echo "evehap $t damage-filter ss $(date -u +%FT%TZ)"
    extra=(-- --damage-filter --library-type single-stranded); run "bam.$t.damage-filter.ss.json" $t "${ss[@]}"
  fi
done
echo DONE
