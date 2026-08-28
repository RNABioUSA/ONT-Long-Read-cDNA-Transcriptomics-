# file: IAV_all_counts_and_summary_with_total_primary.sh
#
# This script summarizes IAV alignments and IsoQuant assignment information
# across all sequencing samples.
#
# For each sample, the script:
#   1. Identifies the corresponding IsoQuant BAM and output files.
#   2. Obtains mapped alignment counts for each of the eight IAV genome
#      segments using `samtools idxstats`.
#   3. Calculates the total number of mapped IAV alignments.
#   4. Counts primary IAV alignments by excluding secondary and supplementary
#      alignments with `samtools view -F 2304`.
#   5. Counts all primary alignments across the complete host–viral BAM file.
#   6. Calculates the fraction of all primary alignments attributable to IAV.
#   7. Summarizes IsoQuant IAV gene counts, transcript counts, and
#      read-assignment classifications.
#   8. Writes an individual summary file for each sample.
#   9. Generates a combined TSV containing the viral segment counts and
#      alignment-level QC metrics for downstream statistical analysis.
#
# NOTE:
# Per-segment viral counts in the combined TSV are obtained from
# `samtools idxstats` and therefore represent mapped alignment records.
# The `primary_only_iav_alignments` column is calculated separately using
# `samtools view -F 2304` across all eight IAV segments.
# file: IAV_all_counts_and_summary_with_total_primary.sh
#!/bin/bash
set -euo pipefail
shopt -s nullglob

ROOT="/bigdrive/Troy/Davis"
OUT_DIR="${ROOT}/iav_summaries2"
COMBINED_TSV="${OUT_DIR}/combined_iav_brief_summary.tsv"

IAV_SEGS=(
  NC_002016.1
  NC_002017.1
  NC_002018.1
  NC_002019.1
  NC_002020.1
  NC_002021.1
  NC_002022.1
  NC_002023.1
)

mkdir -p "$OUT_DIR"

find_sample_dir() {
  local barcode_dir="$1"
  local sample_dir

  sample_dir="$(find "$barcode_dir" -mindepth 1 -maxdepth 1 -type d ! -name '*Isoquant' | sort | head -n 1 || true)"
  [[ -n "$sample_dir" ]] || return 1
  printf '%s\n' "$sample_dir"
}

find_file_or_empty() {
  local base_dir="$1"
  local pattern="$2"
  find "$base_dir" -type f -name "$pattern" | sort | head -n 1 || true
}

safe_fraction() {
  local numerator="$1"
  local denominator="$2"
  awk -v n="$numerator" -v d="$denominator" 'BEGIN { if (d > 0) printf "%.10f\n", n / d; else print "0" }'
}

write_combined_header() {
  {
    printf 'sample\tbarcode'
    for seg in "${IAV_SEGS[@]}"; do
      printf '\t%s_mapped_reads' "$seg"
    done
    printf '\ttotal_iav_mapped_reads'
    printf '\tprimary_only_iav_alignments'
    printf '\ttotal_primary_all_alignments'
    printf '\tviral_primary_fraction_of_all_primary\n'
  } > "$COMBINED_TSV"
}

append_combined_row() {
  local sample_name="$1"
  local barcode_name="$2"
  local bam="$3"

  local seg
  local primary_iav
  local total_primary_all
  local total_iav_mapped=0
  local viral_fraction

  declare -A seg_counts=()
  for seg in "${IAV_SEGS[@]}"; do
    seg_counts["$seg"]=0
  done

  while IFS=$'\t' read -r ref_name ref_len mapped unmapped; do
    if [[ -n "${seg_counts[$ref_name]+x}" ]]; then
      seg_counts["$ref_name"]="$mapped"
      total_iav_mapped=$((total_iav_mapped + mapped))
    fi
  done < <(samtools idxstats "$bam")

  primary_iav="$(samtools view -F 2304 -c "$bam" "${IAV_SEGS[@]}")"
  total_primary_all="$(samtools view -F 2304 -c "$bam")"
  viral_fraction="$(safe_fraction "$primary_iav" "$total_primary_all")"

  {
    printf '%s\t%s' "$sample_name" "$barcode_name"
    for seg in "${IAV_SEGS[@]}"; do
      printf '\t%s' "${seg_counts[$seg]}"
    done
    printf '\t%s' "$total_iav_mapped"
    printf '\t%s' "$primary_iav"
    printf '\t%s' "$total_primary_all"
    printf '\t%s\n' "$viral_fraction"
  } >> "$COMBINED_TSV"
}

summarize_sample() {
  local barcode_dir="$1"
  local barcode_name sample_dir sample_name
  local bam gene_counts tx_counts read_assign out_file
  local total_iav_mapped primary_iav total_primary_all viral_fraction
  local missing=0

  barcode_name="$(basename "$barcode_dir")"
  sample_dir="$(find_sample_dir "$barcode_dir")"
  sample_name="$(basename "$sample_dir")"
  out_file="${OUT_DIR}/${sample_name}_summary.txt"

  bam="$(find_file_or_empty "$sample_dir" 'OUT_barcode*.pychopper_*.bam')"
  gene_counts="$(find_file_or_empty "$sample_dir" 'OUT.gene_counts.tsv')"
  tx_counts="$(find_file_or_empty "$sample_dir" 'OUT.transcript_counts.tsv')"
  read_assign="$(find_file_or_empty "$sample_dir" 'OUT.read_assignments.tsv.gz')"

  echo "Processing ${sample_name}" >&2
  echo "  sample_dir   = ${sample_dir}" >&2
  echo "  bam          = ${bam:-<missing>}" >&2
  echo "  gene_counts  = ${gene_counts:-<missing>}" >&2
  echo "  tx_counts    = ${tx_counts:-<missing>}" >&2
  echo "  read_assign  = ${read_assign:-<missing>}" >&2

  [[ -n "$bam" && -f "$bam" ]] || { echo "Missing BAM for ${sample_name}" >&2; missing=1; }
  [[ -n "$gene_counts" && -f "$gene_counts" ]] || { echo "Missing gene counts for ${sample_name}" >&2; missing=1; }
  [[ -n "$tx_counts" && -f "$tx_counts" ]] || { echo "Missing transcript counts for ${sample_name}" >&2; missing=1; }
  [[ -n "$read_assign" && -f "$read_assign" ]] || { echo "Missing read assignments for ${sample_name}" >&2; missing=1; }

  [[ "$missing" -eq 0 ]] || return 1

  total_iav_mapped="$(samtools idxstats "$bam" | awk '$1 ~ /^NC_/ {sum += $3} END {print sum + 0}')"
  primary_iav="$(samtools view -F 2304 -c "$bam" "${IAV_SEGS[@]}")"
  total_primary_all="$(samtools view -F 2304 -c "$bam")"
  viral_fraction="$(safe_fraction "$primary_iav" "$total_primary_all")"

  {
    echo "IAV SUMMARY FOR ${sample_name}"
    echo "========================="
    echo
    echo "Barcode directory: ${barcode_name}"
    echo "Sample directory: ${sample_dir}"
    echo "BAM: ${bam}"
    echo "Gene counts: ${gene_counts}"
    echo "Transcript counts: ${tx_counts}"
    echo "Read assignments: ${read_assign}"
    echo

    echo "1. Viral reads per IAV segment"
    samtools idxstats "$bam" | grep '^NC_' || true
    echo

    echo "2. Total IAV mapped reads"
    echo "$total_iav_mapped"
    echo

    echo "3. Primary-only IAV alignments"
    echo "$primary_iav"
    echo

    echo "4. Total primary alignments across all references"
    echo "$total_primary_all"
    echo

    echo "5. Fraction of all primary alignments that are viral"
    echo "$viral_fraction"
    echo

    echo "6. IsoQuant IAV gene counts"
    grep 'IAV_' "$gene_counts" || true
    echo

    echo "7. IsoQuant IAV transcript counts"
    grep 'IAV_' "$tx_counts" || true
    echo

    echo "8. Number of IAV read assignments"
    zgrep -v '^#' "$read_assign" | grep -c 'IAV_' || true
    echo

    echo "9. IAV read assignment classes"
    zgrep -v '^#' "$read_assign" | grep 'IAV_' | cut -f6 | sort | uniq -c | sort -nr || true
    echo

    echo "10. IAV transcript classification summary"
    zgrep -v '^#' "$read_assign" | grep 'IAV_' | grep -o 'Classification=[^;]*' | sort | uniq -c | sort -nr || true
    echo

    echo "11. All IAV read assignments"
    zgrep -v '^#' "$read_assign" | grep 'IAV_' || true
  } > "$out_file"

  append_combined_row "$sample_name" "$barcode_name" "$bam"
  echo "Wrote $out_file"
}

main() {
  local barcode_dir
  local found_any=0

  write_combined_header

  for barcode_dir in "${ROOT}"/barcode*; do
    [[ -d "$barcode_dir" ]] || continue
    found_any=1
    summarize_sample "$barcode_dir" || echo "Failed for ${barcode_dir}" >&2
  done

  [[ "$found_any" -eq 1 ]] || {
    echo "No barcode directories found under ${ROOT}" >&2
    exit 1
  }

  echo "Wrote $COMBINED_TSV"
}

main "$@"