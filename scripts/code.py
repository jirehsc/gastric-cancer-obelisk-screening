#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Single-Accession Obelisk / Oblin Prototype Screen (rnaSPAdes contigs/hits)
# ==============================================================================

ACCESSION="${1:-ERR15562891}"
INPUT_FASTA="${2:-results/${ACCESSION}/rnaspades/transcripts.fasta}"
OUT_DIR="${3:-prototype_runs/${ACCESSION}}"

# Tunable scoping-review-informed thresholds (adjust as needed)
TARGET_MIN_LEN=900      # ~1 kb Obelisk window lower bound (nt)
TARGET_MAX_LEN=1300     # ~1 kb / ~1.1-1.2 kb upper bound (nt)
MIN_KEEP_LEN=250        # Drop tiny fragments below this length
MIN_ORF_AA=50           # Captures ~50 aa (Oblin-2-like) up to ~200+ aa (Oblin-1-like)
KMER_OVERLAP=25         # Terminal 5'-3' k-mer overlap size for circularity clue
MAX_REPEAT_FRAC=0.25    # >25% tandem/low-complexity repeat flag

mkdir -p "$OUT_DIR"

if [[ ! -f "$INPUT_FASTA" ]]; then
  echo "ERROR: Input FASTA not found at: $INPUT_FASTA" >&2
  echo "Usage: $0 <ACCESSION> <PATH_TO_FASTA> [OUT_DIR]" >&2
  exit 1
fi

HAS_RNAFOLD=0
if command -v RNAfold >/dev/null 2>&1; then
  HAS_RNAFOLD=1
fi

python3 - "$ACCESSION" "$INPUT_FASTA" "$OUT_DIR" "$TARGET_MIN_LEN" "$TARGET_MAX_LEN" "$MIN_KEEP_LEN" "$MIN_ORF_AA" "$KMER_OVERLAP" "$MAX_REPEAT_FRAC" "$HAS_RNAFOLD" <<'PYEOF'
import csv
import os
import re
import subprocess
import sys
from collections import Counter

(
    accession,
    fasta_path,
    out_dir,
    target_min_len,
    target_max_len,
    min_keep_len,
    min_orf_aa,
    kmer_overlap,
    max_repeat_frac,
    has_rnafold,
) = (
    sys.argv[1],
    sys.argv[2],
    sys.argv[3],
    int(sys.argv[4]),
    int(sys.argv[5]),
    int(sys.argv[6]),
    int(sys.argv[7]),
    int(sys.argv[8]),
    float(sys.argv[9]),
    int(sys.argv[10]),
)

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def read_fasta(path):
    records = []
    header = None
    chunks = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(re.sub(r"\s+", "", line))
        if header is not None:
            records.append((header, "".join(chunks).upper()))
    return records


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def gc_content(seq):
    if not seq:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    return round(100.0 * gc / len(seq), 1)


def repeat_fraction(seq):
    """Estimate tandem/homopolymer/short-period repeat fraction."""
    n = len(seq)
    if n < 20:
        return 0.0
    flagged = [False] * n
    # Homopolymers >= 6 nt
    for m in re.finditer(r"([ACGT])\1{5,}", seq):
        for i in range(m.start(), m.end()):
            flagged[i] = True
    # Direct tandem repeats of motif length 2..15 repeated >= 2.5 times
    for unit_len in range(2, 16):
        pattern = re.compile(rf"([ACGT]{{{unit_len}}})\1{{1,}}(?:[ACGT]{{1,{unit_len-1}}})?")
        for m in pattern.finditer(seq):
            if (m.end() - m.start()) >= unit_len * 2 + 2:
                for i in range(m.start(), m.end()):
                    flagged[i] = True
    return round(sum(flagged) / n, 3)


def check_circular_signal(seq, k=25):
    """Check 5'-3' terminal k-mer overlap or internal repeat duplication."""
    n = len(seq)
    if n < max(k * 2, 60):
        return "none", ""
    prefix = seq[:k]
    suffix = seq[-k:]
    if "N" not in prefix and prefix == suffix:
        return "terminal_overlap", f"exact_{k}nt_5p_3p"
    # Check if prefix appears again near the 3' end
    tail_region = seq[max(k, n - 120):]
    if "N" not in prefix and prefix in tail_region:
        return "near_end_repeat", f"{k}nt_prefix_in_tail"
    # Check internal k-mer duplication (concatemer/repeat clue)
    kmers = [seq[i:i+21] for i in range(0, n - 20, 7) if "N" not in seq[i:i+21]]
    if kmers:
        counts = Counter(kmers)
        multi = sum(1 for c in counts.values() if c >= 2)
        if multi >= 3:
            return "internal_repeat", f"{multi}_repeated_21mers"
    return "none", ""


def best_orfs_6frame(seq, min_aa=50):
    """Find longest ORFs across all 6 frames (ATG-to-stop or stop-to-stop fallback)."""
    hits = []
    for strand, s in [("+", seq), ("-", revcomp(seq))]:
        for frame in range(3):
            sub = s[frame:]
            aa_chars = []
            for i in range(0, len(sub) - 2, 3):
                codon = sub[i:i+3]
                aa_chars.append(CODON_TABLE.get(codon, "X"))
            aa_seq = "".join(aa_chars)
            # Split on stop codons '*'
            for segment in aa_seq.split("*"):
                if len(segment) < min_aa:
                    continue
                m_idx = segment.find("M")
                if m_idx != -1 and (len(segment) - m_idx) >= min_aa:
                    orf_aa = segment[m_idx:]
                    hits.append((len(orf_aa), strand, frame + 1, "ATG_ORF", len(orf_aa)))
                else:
                    hits.append((len(segment), strand, frame + 1, "STOP_FREE_FRAG", len(segment)))
    hits.sort(key=lambda x: x[0], reverse=True)
    if not hits:
        return 0, "none"
    top = hits[0]
    summary = f"{top[1]}F{top[2]}:{top[4]}aa({top[3]})"
    if len(hits) > 1:
        summary += f";+{len(hits)-1}_more"
    return top[0], summary


def run_rnafold_if_available(seq, contig_id, tmp_dir):
    """Optional secondary structure check via ViennaRNA RNAfold."""
    if not has_rnafold or len(seq) > 2500:
        return "", ""
    in_fa = os.path.join(tmp_dir, f"{contig_id}.fa")
    with open(in_fa, "w", encoding="utf-8") as fh:
        fh.write(f">{contig_id}\n{seq}\n")
    try:
        res = subprocess.run(
            ["RNAfold", "--noPS"],
            stdin=open(in_fa, "rb"),
            capture_output=True,
            text=True,
            timeout=20,
            check=False,
        )
        lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
        if len(lines) >= 2:
            struct_line = lines[1]
            m = re.search(r"^([.()]+)\s+\(\s*([+-]?\d+(?:\.\d+)?)\s*\)$", struct_line)
            if m:
                dot = m.group(1)
                mfe = float(m.group(2))
                paired = dot.count("(") + dot.count(")")
                pair_frac = round(paired / max(len(dot), 1), 2)
                mfe_per_nt = round(mfe / max(len(seq), 1), 3)
                return f"MFE={mfe}({mfe_per_nt}/nt)", f"pair_frac={pair_frac}"
    except Exception:
        pass
    return "", ""


records = read_fasta(fasta_path)
tmp_dir = os.path.join(out_dir, "_tmp_fold")
os.makedirs(tmp_dir, exist_ok=True)

rows = []
for idx, (cid, seq) in enumerate(records, start=1):
    length = len(seq)
    if length < min_keep_len:
        continue

    gc = gc_content(seq)
    rep_frac = repeat_fraction(seq)
    circ_type, circ_detail = check_circular_signal(seq, k=kmer_overlap)
    max_orf_aa, orf_summary = best_orfs_6frame(seq, min_aa=min_orf_aa)
    mfe_info, pair_info = run_rnafold_if_available(seq, f"c{idx}_{cid[:20]}", tmp_dir)

    in_1kb_band = target_min_len <= length <= target_max_len
    has_circ = circ_type in ("terminal_overlap", "near_end_repeat")
    has_orf = max_orf_aa >= min_orf_aa
    high_rep = rep_frac > max_repeat_frac

    # Scoping-review triage tier
    if high_rep and not has_orf:
        tier = "Likely Artifact"
        reason = f"repeat_frac={rep_frac}> {max_repeat_frac}; no_ORF>={min_orf_aa}aa"
    elif has_circ and in_1kb_band and has_orf and not high_rep:
        tier = "High-Confidence"
        reason = "circular_clue+~1kb_len+ORF"
    elif (in_1kb_band and has_orf) or (has_circ and has_orf) or (in_1kb_band and circ_type != "none"):
        tier = "Putative"
        flags = []
        if in_1kb_band:
            flags.append("~1kb_len")
        if circ_type != "none":
            flags.append(circ_type)
        if has_orf:
            flags.append(f"ORF>={min_orf_aa}aa")
        if high_rep:
            flags.append(f"high_rep({rep_frac})")
        reason = "+".join(flags)
    else:
        tier = "Likely Artifact"
        reason = "missing_primary_indicators"

    rows.append({
        "accession": accession,
        "contig_id": cid,
        "length_nt": length,
        "gc_pct": gc,
        "repeat_frac": rep_frac,
        "circular_signal": circ_type,
        "circular_detail": circ_detail,
        "max_orf_aa": max_orf_aa,
        "orf_summary": orf_summary,
        "rnafold_mfe": mfe_info,
        "rnafold_pairing": pair_info,
        "tier": tier,
        "triage_notes": reason,
    })

# Sort High-Confidence first, then Putative, then Likely Artifact
tier_order = {"High-Confidence": 0, "Putative": 1, "Likely Artifact": 2}
rows.sort(key=lambda r: (tier_order.get(r["tier"], 9), -r["max_orf_aa"], abs(r["length_nt"] - 1050)))

tsv_path = os.path.join(out_dir, f"candidate_summary_{accession}.tsv")
fieldnames = [
    "accession",
    "contig_id",
    "length_nt",
    "gc_pct",
    "repeat_frac",
    "circular_signal",
    "circular_detail",
    "max_orf_aa",
    "orf_summary",
    "rnafold_mfe",
    "rnafold_pairing",
    "tier",
    "triage_notes",
]

with open(tsv_path, "w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

counts = Counter(r["tier"] for r in rows)
print(f"\n=== Prototype Summary for {accession} ===")
print(f"Input FASTA : {fasta_path} ({len(records)} total sequences, {len(rows)} >= {min_keep_len} nt)")
print(f"RNAfold used: {'yes' if has_rnafold else 'no (not in PATH)'}")
print(f"Tiers       : High-Confidence={counts['High-Confidence']} | Putative={counts['Putative']} | Likely Artifact={counts['Likely Artifact']}")
print(f"Saved table : {tsv_path}\n")

preview = rows[:15]
if preview:
    cols = ["contig_id", "length_nt", "circular_signal", "max_orf_aa", "repeat_frac", "tier", "triage_notes"]
    print("\t".join(cols))
    for r in preview:
        print("\t".join(str(r[c]) for c in cols))
else:
    print("No contigs passed the minimum length filter.")
PYEOF

rm -rf "$OUT_DIR/_tmp_fold"
