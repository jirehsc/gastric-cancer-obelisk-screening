#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  01_screen_batch.sh -r RUNS_FILE -m MACHINE_TAG -x HOST_BT2_PREFIX -o OBELISK_FA [-p OBLIN_FAA] [-w WORK_DIR] [-t THREADS]

Example:
  ./scripts/01_screen_batch.sh \
    -r data/runs_desktop.txt \
    -m desktop \
    -x /path/to/indexes/GRCh38_noalt_as \
    -o /path/to/refs/obelisks_ref.fa \
    -p /path/to/refs/oblins_ref.faa \
    -w /mnt/ssd/obelisk_work \
    -t 8
EOF
  exit 1
}

RUNS_FILE=""
MACHINE_TAG=""
HOST_PREFIX=""
OBELISK_FA=""
OBLIN_FAA=""
WORK_DIR="${TMPDIR:-/tmp}/gastric_obelisk_work"
THREADS=4

while getopts ":r:m:x:o:p:w:t:h" opt; do
  case "$opt" in
    r) RUNS_FILE="$OPTARG" ;;
    m) MACHINE_TAG="$OPTARG" ;;
    x) HOST_PREFIX="$OPTARG" ;;
    o) OBELISK_FA="$OPTARG" ;;
    p) OBLIN_FAA="$OPTARG" ;;
    w) WORK_DIR="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    h|*) usage ;;
  esac
done

[[ -z "$RUNS_FILE" || -z "$MACHINE_TAG" || -z "$HOST_PREFIX" || -z "$OBELISK_FA" ]] && usage
[[ ! -f "$RUNS_FILE" ]] && { echo "ERROR: Runs file not found: $RUNS_FILE" >&2; exit 1; }

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT_TSV="${REPO_ROOT}/results/summary_${MACHINE_TAG}.tsv"
NONHOST_DIR="${WORK_DIR}/nonhost_reads"
TMP_RUN_DIR="${WORK_DIR}/tmp_runs"

mkdir -p "${REPO_ROOT}/results" "${NONHOST_DIR}" "${TMP_RUN_DIR}"

# Build Bowtie2 index for Obelisk reference FASTA if missing
OBELISK_IDX="${WORK_DIR}/obelisk_ref_idx"
mkdir -p "${OBELISK_IDX}"
if [[ ! -f "${OBELISK_IDX}/obelisk_ref.1.bt2" && ! -f "${OBELISK_IDX}/obelisk_ref.1.bt2l" ]]; then
  bowtie2-build --threads "${THREADS}" "${OBELISK_FA}" "${OBELISK_IDX}/obelisk_ref" >/dev/null
fi

# Initialize summary TSV with header if not present
if [[ ! -f "$OUT_TSV" ]]; then
  printf "Run\tMachine\tRaw_Reads_Est\tClean_Reads\tNonHost_Reads\tNonHost_Pct\tObelisk_Mapped_Reads\tHit_Flag\tStatus\n" > "$OUT_TSV"
fi

while IFS= read -r run || [[ -n "$run" ]]; do
  run="$(echo "$run" | tr -d '[:space:]')"
  [[ -z "$run" || "$run" == \#* ]] && continue

  # Skip if already recorded as OK in summary TSV
  if awk -F'\t' -v r="$run" '$1 == r && $9 == "OK" { found=1 } END { exit !found }' "$OUT_TSV"; then
    echo "[${MACHINE_TAG}] Skipping already completed run: ${run}"
    continue
  fi

  echo "[${MACHINE_TAG}] Processing ${run}..."
  run_dir="${TMP_RUN_DIR}/${run}"
  mkdir -p "$run_dir"

  set +e
  prefetch --output-directory "$run_dir" "$run" >/dev/null 2>&1
  pf_rc=$?
  fasterq-dump --split-files --threads "$THREADS" --temp "$run_dir" --outdir "$run_dir" "${run_dir}/${run}/${run}.sra" >/dev/null 2>&1 || \
    fasterq-dump --split-files --threads "$THREADS" --temp "$run_dir" --outdir "$run_dir" "$run" >/dev/null 2>&1
  fq_rc=$?

  r1="${run_dir}/${run}_1.fastq"
  r2="${run_dir}/${run}_2.fastq"
  if [[ ! -f "$r1" || ! -f "$r2" ]]; then
    printf "%s\t%s\t0\t0\t0\t0.00\t0\t0\tFETCH_FAILED\n" "$run" "$MACHINE_TAG" >> "$OUT_TSV"
    rm -rf "$run_dir"
    set -e
    continue
  fi

  raw_lines=$(wc -l < "$r1")
  raw_reads=$((raw_lines / 4))

  trim1="${run_dir}/${run}_trim_1.fastq.gz"
  trim2="${run_dir}/${run}_trim_2.fastq.gz"
  fastp \
    -i "$r1" -I "$r2" \
    -o "$trim1" -O "$trim2" \
    --detect_adapter_for_pe \
    --qualified_quality_phred 20 \
    --length_required 50 \
    --thread "$THREADS" \
    --json "${run_dir}/fastp.json" \
    --html /dev/null >/dev/null 2>&1
  fp_rc=$?

  clean_reads=$(python3 -c "import json; d=json.load(open('${run_dir}/fastp.json')); print(d['summary']['after_filtering']['total_reads']//2)" 2>/dev/null || echo 0)

  nonhost1="${NONHOST_DIR}/${run}_nonhost_1.fastq.gz"
  nonhost2="${NONHOST_DIR}/${run}_nonhost_2.fastq.gz"
  bowtie2 \
    -p "$THREADS" \
    --very-sensitive \
    -x "$HOST_PREFIX" \
    -1 "$trim1" -2 "$trim2" \
    --un-conc-gz "${NONHOST_DIR}/${run}_nonhost_%.fastq.gz" \
    -S /dev/null 2>"${run_dir}/host_bt2.log"
  bt_host_rc=$?

  if [[ -f "${NONHOST_DIR}/${run}_nonhost_1.fastq.gz" ]]; then
    mv "${NONHOST_DIR}/${run}_nonhost_1.fastq.gz" "$nonhost1"
    mv "${NONHOST_DIR}/${run}_nonhost_2.fastq.gz" "$nonhost2"
  fi

  nonhost_reads=0
  if [[ -f "$nonhost1" ]]; then
    nh_lines=$(zcat "$nonhost1" | wc -l)
    nonhost_reads=$((nh_lines / 4))
  fi

  nonhost_pct=$(awk -v nh="$nonhost_reads" -v cl="$clean_reads" 'BEGIN { if (cl > 0) printf "%.2f", (nh/cl)*100; else printf "0.00" }')

  obelisk_hits=0
  if [[ -f "$nonhost1" && "$nonhost_reads" -gt 0 ]]; then
    obelisk_hits=$(bowtie2 \
      -p "$THREADS" \
      --very-sensitive \
      -x "${OBELISK_IDX}/obelisk_ref" \
      -1 "$nonhost1" -2 "$nonhost2" 2>/dev/null | \
      awk '$2 != 4 { c++ } END { print c+0 }')
  fi

  # Optional Prodigal + HMMER screen on single-end/merged non-host reads if OBLIN_FAA is provided
  oblin_hits=0
  if [[ -n "$OBLIN_FAA" && -f "$OBLIN_FAA" && -f "$nonhost1" && "$nonhost_reads" -gt 0 ]]; then
    if command -v prodigal >/dev/null 2>&1 && command -v hmmsearch >/dev/null 2>&1; then
      zcat "$nonhost1" | awk 'NR%4==1 {sub(/^@/, ">"); print} NR%4==2 {print}' > "${run_dir}/nh_r1.fa"
      prodigal -i "${run_dir}/nh_r1.fa" -a "${run_dir}/nh_aa.faa" -p meta -q 2>/dev/null || true
      if [[ -s "${run_dir}/nh_aa.faa" ]]; then
        oblin_hits=$(hmmsearch --domtblout /dev/stdout -E 1e-3 --cpu "$THREADS" "$OBLIN_FAA" "${run_dir}/nh_aa.faa" 2>/dev/null | awk '!/^#/ { c++ } END { print c+0 }')
      fi
    fi
  fi

  total_signal=$((obelisk_hits + oblin_hits))
  hit_flag=0
  [[ "$total_signal" -gt 0 ]] && hit_flag=1

  if [[ "$pf_rc" -eq 0 && "$fq_rc" -eq 0 && "$fp_rc" -eq 0 && "$bt_host_rc" -eq 0 ]]; then
    status="OK"
  else
    status="PARTIAL_WARN"
  fi

  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$run" "$MACHINE_TAG" "$raw_reads" "$clean_reads" "$nonhost_reads" "$nonhost_pct" "$total_signal" "$hit_flag" "$status" >> "$OUT_TSV"

  # Keep non-host reads only if hit_flag==1, otherwise remove heavy temp files
  if [[ "$hit_flag" -eq 0 ]]; then
    rm -f "$nonhost1" "$nonhost2"
  fi
  rm -rf "$run_dir"
  set -e

done < "$RUNS_FILE"

echo "[${MACHINE_TAG}] Batch screening complete -> ${OUT_TSV}"
