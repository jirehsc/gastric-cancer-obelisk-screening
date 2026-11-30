#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  02_assemble_hits.sh -w WORK_DIR [-t THREADS] [-m MIN_LEN]

Example:
  ./scripts/02_assemble_hits.sh -w /mnt/ssd/obelisk_work -t 8 -m 300
EOF
  exit 1
}

WORK_DIR="${TMPDIR:-/tmp}/gastric_obelisk_work"
THREADS=4
MIN_LEN=300

while getopts ":w:t:m:h" opt; do
  case "$opt" in
    w) WORK_DIR="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    m) MIN_LEN="$OPTARG" ;;
    h|*) usage ;;
  esac
done

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
NONHOST_DIR="${WORK_DIR}/nonhost_reads"
SPADES_ROOT="${WORK_DIR}/spades_out"
HITS_DIR="${REPO_ROOT}/results/hits"

mkdir -p "${SPADES_ROOT}" "${HITS_DIR}"

# Collect unique Run IDs where Hit_Flag == 1 across all summary_*.tsv files
mapfile -t HIT_RUNS < <(
  awk -F'\t' 'FNR > 1 && $8 == 1 { print $1 }' "${REPO_ROOT}"/results/summary_*.tsv 2>/dev/null | sort -u
)

if [[ "${#HIT_RUNS[@]}" -eq 0 ]]; then
  echo "No positive candidate runs (Hit_Flag == 1) found in results/summary_*.tsv."
  exit 0
fi

MANIFEST="${HITS_DIR}/assembly_summary.tsv"
printf "Run\tContigs_Total\tContigs_Ge_MinLen\tMax_Contig_Len\tObelisk_Band_800_1500nt\tFASTA_Path\tRNAfold_Out\n" > "$MANIFEST"

for run in "${HIT_RUNS[@]}"; do
  nh1="${NONHOST_DIR}/${run}_nonhost_1.fastq.gz"
  nh2="${NONHOST_DIR}/${run}_nonhost_2.fastq.gz"

  if [[ ! -f "$nh1" || ! -f "$nh2" ]]; then
    echo "WARNING: Non-host reads missing for hit run ${run}; skipping assembly." >&2
    continue
  fi

  echo "Assembling ${run} with rnaSPAdes..."
  out_dir="${SPADES_ROOT}/${run}"
  rm -rf "$out_dir"
  rnaspades.py -1 "$nh1" -2 "$nh2" -t "$THREADS" -o "$out_dir" >/dev/null

  transcripts_fa="${out_dir}/transcripts.fasta"
  [[ ! -f "$transcripts_fa" ]] && transcripts_fa="${out_dir}/contigs.fasta"

  if [[ ! -f "$transcripts_fa" ]]; then
    echo "WARNING: No assembly FASTA produced for ${run}." >&2
    continue
  fi

  hit_fa="${HITS_DIR}/${run}_candidates.fa"
  seqkit seq -m "$MIN_LEN" "$transcripts_fa" | sed "s/^>/>${run}_/" > "$hit_fa"

  stats=$(awk '
    /^>/ { if (seqlen > 0) { total++; if (seqlen >= 800 && seqlen <= 1500) band++; if (seqlen > maxlen) maxlen = seqlen } seqlen = 0; next }
    { seqlen += length($0) }
    END { if (seqlen > 0) { total++; if (seqlen >= 800 && seqlen <= 1500) band++; if (seqlen > maxlen) maxlen = seqlen } printf "%d\t%d\t%d", total, maxlen, band }
  ' "$hit_fa")

  ge_cnt=$(echo "$stats" | awk -F'\t' '{print $1}')
  max_len=$(echo "$stats" | awk -F'\t' '{print $2}')
  band_cnt=$(echo "$stats" | awk -F'\t' '{print $3}')
  total_raw=$(grep -c '^>' "$transcripts_fa" || echo 0)

  rnafold_txt="${HITS_DIR}/${run}_rnafold.txt"
  if [[ -s "$hit_fa" ]]; then
    RNAfold --noPS < "$hit_fa" > "$rnafold_txt"
  else
    : > "$rnafold_txt"
  fi

  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$run" "$total_raw" "$ge_cnt" "$max_len" "$band_cnt" "$hit_fa" "$rnafold_txt" >> "$MANIFEST"
done

echo "Assembly & RNAfold complete. Outputs in ${HITS_DIR}"

# -------------------------------------------------------------------------
# Extract top 10 longest non-Obelisk contigs (>= 500 nt) for BLASTn
# -------------------------------------------------------------------------
NON_OBELISK_FA="results/hits/${RUN}_coassembled_microbiome.fa"

if [[ -s "${SPADES_OUT}/transcripts.fasta" ]]; then
  if [[ -s "results/hits/${RUN}_obelisk_hits.fa" ]]; then
    # Exclude Obelisk hit IDs, keep contigs >= 500 nt, sort longest-first, take top 10
    seqkit grep -v -f <(seqkit seq -n -i "results/hits/${RUN}_obelisk_hits.fa") \
      "${SPADES_OUT}/transcripts.fasta" \
      | seqkit seq -m 500 \
      | seqkit sort -l -r \
      | seqkit head -n 10 \
      > "${NON_OBELISK_FA}"
  else
    # Fallback if candidate list is empty: export top 10 longest contigs >= 500 nt
    seqkit seq -m 500 "${SPADES_OUT}/transcripts.fasta" \
      | seqkit sort -l -r \
      | seqkit head -n 10 \
      > "${NON_OBELISK_FA}"
  fi
fi
