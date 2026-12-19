#!/usr/bin/env bash
# Annotate a modkit bedMethyl file with MNP-Flex probe IDs, then classify it.
#
# MNP-Flex scores MGMT only for rows whose IlmnID is the literal "MGMT".
# In MNP-flex.bed that ID is one 1 kb window, chr10:129466536-129467536.
# An exact start join never labels the CpGs inside the window. Overlap does:
# each overlapping CpG keeps its own start, coverage and methylation, and the
# model then keeps the starts in its 137-position list.
#
# The annotated file already has chr, start, end, coverage,
# methylation_percentage and IlmnID. It is passed through unchanged. Nanopore
# preprocessing inside the vendor launcher is disabled so it cannot treat this
# file as raw bedMethyl and drop the MGMT label.
set -euo pipefail

INPUT_FILE=""
SAMPLE_ID=""
OUT_DIR="/output/"
MODE=""
SAMPLE_TYPE=""
THRESHOLD=""
TECHNOLOGY=""
COLUMNS=""
IMPUTE=""
JSON_REPORT=""
PREPARE_ONLY=0
REFERENCE_BED=""
PREPARED_OUTPUT=""

usage() {
  echo "Usage: mnpflex_prepare_input.sh --input BED --out_dir DIR [mnpflex flags]" >&2
  echo "       mnpflex_prepare_input.sh --prepare-only --input BED --reference BED --prepared-output FILE" >&2
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --input) INPUT_FILE="${2:-}"; shift ;;
    --sample) SAMPLE_ID="${2:-}"; shift ;;
    --out_dir) OUT_DIR="${2:-}"; shift ;;
    --mode) MODE="${2:-}"; shift ;;
    --sample_type) SAMPLE_TYPE="${2:-}"; shift ;;
    --threshold) THRESHOLD="${2:-}"; shift ;;
    --technology) TECHNOLOGY="${2:-}"; shift ;;
    --columns) COLUMNS="${2:-}"; shift ;;
    --impute) IMPUTE="${2:-}"; shift ;;
    --json) JSON_REPORT="${2:-}"; shift ;;
    --prepare-only) PREPARE_ONLY=1 ;;
    --reference) REFERENCE_BED="${2:-}"; shift ;;
    --prepared-output) PREPARED_OUTPUT="${2:-}"; shift ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown parameter: $1" >&2
      usage
      exit 1
      ;;
  esac
  shift
done

if [[ -z "$INPUT_FILE" || ! -f "$INPUT_FILE" ]]; then
  echo "MNP-Flex input file not found: ${INPUT_FILE:-<missing>}" >&2
  exit 1
fi

find_mnpflex_home() {
  if [[ -n "${MNPFLEX_HOME:-}" && -d "$MNPFLEX_HOME" ]]; then
    printf '%s\n' "$MNPFLEX_HOME"
    return 0
  fi
  local candidate
  for candidate in /opt/epx/library/mnpflex /app/mnpflex /usr/local/lib/R/site-library/mnpflex; do
    if [[ -d "$candidate" ]]; then
      printf '%s\n' "$candidate"
      return 0
    fi
  done
  if command -v Rscript >/dev/null 2>&1; then
    local located
    located="$(Rscript --vanilla -e 'cat(system.file(package="mnpflex"))' 2>/dev/null || true)"
    if [[ -n "$located" && -d "$located" ]]; then
      printf '%s\n' "$located"
      return 0
    fi
  fi
  return 1
}

find_reference_bed() {
  if [[ -n "$REFERENCE_BED" && -f "$REFERENCE_BED" ]]; then
    printf '%s\n' "$REFERENCE_BED"
    return 0
  fi
  local home candidate
  home="$(find_mnpflex_home)" || return 1
  for candidate in \
    "$home/inst/extdata/MNP-flex.bed" \
    "$home/extdata/MNP-flex.bed"
  do
    if [[ -f "$candidate" ]]; then
      printf '%s\n' "$candidate"
      return 0
    fi
  done
  return 1
}

# Already in the column layout read_and_map_input() keeps as-is.
input_has_probe_ids() {
  local header
  IFS= read -r header < "$INPUT_FILE" || return 1
  [[ "$header" == *"IlmnID"* && "$header" == *"methylation_percentage"* ]]
}

prepare_annotated_bed() {
  local reference="$1"
  local destination="$2"
  local work combined
  work="$(mktemp -d "${TMPDIR:-/tmp}/mnpflex-annotate.XXXXXXXX")"
  combined="$work/combined.bed"

  # Same two-pass overlap as preprocess_modkit_combined.sh. The first pass
  # keeps every bedMethyl row that touches a reference interval, including the
  # MGMT window. The second pass emits one row per overlapping reference
  # feature, so a promoter CpG is labeled MGMT as well as any cg probe.
  if ! bedtools intersect -a "$INPUT_FILE" -b "$reference" -wa -wb \
    > "$work/intersect.bed"; then
    rm -rf "$work"
    return 1
  fi
  awk '
    $4 ~ /^[mhC]$/ {
      mod_key = $1 "\t" $2 "\t" $3 "\t" $4 "\t" $6
      if (!seen[mod_key]++) {
        key = $1 "\t" $2 "\t" $3 "\t" $6
        nmod[key] += $12
        ncov[key] = $10
      }
    }
    END {
      for (key in nmod) {
        cov = ncov[key]
        meth = (cov > 0) ? (nmod[key] / cov * 100) : 0
        printf "%s\t%d\t%.2f\n", key, cov, meth
      }
    }
  ' "$work/intersect.bed" | sort -k1,1 -k2,2n > "$combined"

  bedtools intersect -a "$combined" -b "$reference" -wa -wb > "$work/labeled.bed"
  {
    printf 'chr\tstart\tend\tcoverage\tmethylation_percentage\tIlmnID\n'
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$5,$6,$13}' "$work/labeled.bed"
  } > "$destination"
  rm -rf "$work"
}

append_known_flag() {
  local runner="$1"
  local flag="$2"
  local value="$3"
  if [[ -n "$value" ]] && grep -q -- "$flag" "$runner"; then
    FORWARDED+=("$flag" "$value")
  fi
}

run_classifier() {
  local annotated="$1"
  local home runner patched
  home="$(find_mnpflex_home)" || {
    echo "MNP-Flex package directory not found." >&2
    exit 1
  }
  runner=""
  local candidate
  for candidate in "$home/exec/run.sh" /app/mnpflex/exec/run.sh; do
    if [[ -f "$candidate" ]]; then
      runner="$candidate"
      break
    fi
  done
  if [[ -z "$runner" ]]; then
    echo "MNP-Flex run.sh not found under $home." >&2
    exit 1
  fi

  local filename pseudo
  filename="$(basename "$INPUT_FILE")"
  filename="${filename%.gz}"
  pseudo="${filename%.*}"
  if [[ -z "$SAMPLE_ID" ]]; then
    SAMPLE_ID="$pseudo"
  fi

  patched="${work_root}/run-no-reprocess.sh"
  mkdir -p "$work_root"
  # Keep every vendor flag, including --technology for adaptive lookup, but
  # do not run the raw-bedMethyl preprocessor on the annotated file.
  if awk '
    BEGIN { done = 0 }
    !done && $0 ~ /if/ && $0 ~ /TECHNOLOGY/ && $0 ~ /nanopore/ {
      print "if false; then  # ROBIN: bedMethyl probes are already labeled"
      done = 1
      next
    }
    { print }
    END { exit(done ? 0 : 1) }
  ' "$runner" > "$patched"; then
    chmod 0755 "$patched"
    FORWARDED=(bash "$patched" --input "$annotated" --sample "$SAMPLE_ID" --out_dir "$OUT_DIR")
    append_known_flag "$runner" --mode "$MODE"
    append_known_flag "$runner" --sample_type "$SAMPLE_TYPE"
    append_known_flag "$runner" --threshold "$THRESHOLD"
    append_known_flag "$runner" --technology "$TECHNOLOGY"
    append_known_flag "$runner" --columns "$COLUMNS"
    append_known_flag "$runner" --impute "$IMPUTE"
    append_known_flag "$runner" --json "$JSON_REPORT"
    "${FORWARDED[@]}"
    return $?
  fi

  local rscript_runner=""
  for candidate in "$home/exec/docker_run.R" /app/mnpflex/exec/docker_run.R; do
    if [[ -f "$candidate" ]]; then
      rscript_runner="$candidate"
      break
    fi
  done
  if [[ -z "$rscript_runner" ]]; then
    echo "MNP-Flex docker_run.R not found under $home." >&2
    exit 1
  fi
  FORWARDED=(Rscript "$rscript_runner" --input_file "$annotated" --pseudo "$pseudo" --sample "$SAMPLE_ID" --out_dir "$OUT_DIR")
  append_known_flag "$rscript_runner" --mode "$MODE"
  append_known_flag "$rscript_runner" --sample_type "$SAMPLE_TYPE"
  append_known_flag "$rscript_runner" --threshold "$THRESHOLD"
  append_known_flag "$rscript_runner" --technology "$TECHNOLOGY"
  append_known_flag "$rscript_runner" --columns "$COLUMNS"
  append_known_flag "$rscript_runner" --impute "$IMPUTE"
  append_known_flag "$rscript_runner" --json "$JSON_REPORT"
  "${FORWARDED[@]}"
}

if [[ "$PREPARE_ONLY" -eq 1 ]]; then
  if [[ -z "$PREPARED_OUTPUT" ]]; then
    echo "--prepare-only requires --prepared-output." >&2
    exit 1
  fi
  reference="$(find_reference_bed)" || {
    echo "MNP-flex.bed reference not found." >&2
    exit 1
  }
  prepare_annotated_bed "$reference" "$PREPARED_OUTPUT"
  exit 0
fi

reference="$(find_reference_bed)" || {
  echo "MNP-flex.bed reference not found." >&2
  exit 1
}
own_work=0
if [[ -n "${MNPFLEX_PREP_DIR:-}" ]]; then
  work_root="$MNPFLEX_PREP_DIR"
else
  work_root="$(mktemp -d "${TMPDIR:-/tmp}/mnpflex-prep.XXXXXXXX")"
  own_work=1
fi
mkdir -p "$work_root"
cleanup_work() {
  if [[ "$own_work" -eq 1 ]]; then
    rm -rf "$work_root"
  fi
}
trap cleanup_work EXIT
annotated="$work_root/$(basename "$INPUT_FILE")"
if input_has_probe_ids; then
  cp "$INPUT_FILE" "$annotated"
else
  prepare_annotated_bed "$reference" "$annotated"
fi
run_classifier "$annotated"
