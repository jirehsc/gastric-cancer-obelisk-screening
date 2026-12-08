#!/usr/bin/env bash
set -euo pipefail

# ============================================================================
# Preliminary Obelisk / viroid-like RNA candidate screen
#
# This is a sequence-feature triage tool, NOT a validated discovery pipeline.
# It cannot establish circularity, Oblin homology, read support, or contamination
# status. See the output columns and README/audit for evidence that remains
# unassessed. Do not interpret its tiers as biological identifications.
# ============================================================================

ACCESSION="${1:-ERR15562891}"
INPUT_FASTA="${2:-results/${ACCESSION}/rnaspades/transcripts.fasta}"
OUT_DIR="${3:-prototype_runs/${ACCESSION}}"

# Broad exploratory window; length is supporting evidence, not a hard filter.
OBELISK_MIN_LEN=650
OBELISK_MAX_LEN=1600
VIROID_MIN_LEN=200
VIROID_MAX_LEN=600
MIN_KEEP_LEN=200
MIN_ORF_AA=50
KMER_OVERLAP=25
MAX_REPEAT_FRAC=0.25

mkdir -p "$OUT_DIR"
if [[ ! -f "$INPUT_FASTA" ]]; then
  echo "ERROR: Input FASTA not found at: $INPUT_FASTA" >&2
  echo "Usage: $0 <ACCESSION> <PATH_TO_FASTA> [OUT_DIR]" >&2
  exit 1
fi

HAS_RNAFOLD=0
command -v RNAfold >/dev/null 2>&1 && HAS_RNAFOLD=1

python3 - "$ACCESSION" "$INPUT_FASTA" "$OUT_DIR" "$OBELISK_MIN_LEN" "$OBELISK_MAX_LEN" "$VIROID_MIN_LEN" "$VIROID_MAX_LEN" "$MIN_KEEP_LEN" "$MIN_ORF_AA" "$KMER_OVERLAP" "$MAX_REPEAT_FRAC" "$HAS_RNAFOLD" <<'PYEOF'
import csv
import os
import re
import subprocess
import sys
from collections import Counter

(accession, fasta_path, out_dir, obelisk_min, obelisk_max, viroid_min,
 viroid_max, min_keep, min_orf_aa, kmer, max_repeat_frac, has_rnafold) = sys.argv[1:]
obelisk_min, obelisk_max = int(obelisk_min), int(obelisk_max)
viroid_min, viroid_max = int(viroid_min), int(viroid_max)
min_keep, min_orf_aa, kmer = int(min_keep), int(min_orf_aa), int(kmer)
max_repeat_frac, has_rnafold = float(max_repeat_frac), bool(int(has_rnafold))

CODON_TABLE = {
    "TTT":"F", "TTC":"F", "TTA":"L", "TTG":"L", "TCT":"S", "TCC":"S", "TCA":"S", "TCG":"S",
    "TAT":"Y", "TAC":"Y", "TAA":"*", "TAG":"*", "TGT":"C", "TGC":"C", "TGA":"*", "TGG":"W",
    "CTT":"L", "CTC":"L", "CTA":"L", "CTG":"L", "CCT":"P", "CCC":"P", "CCA":"P", "CCG":"P",
    "CAT":"H", "CAC":"H", "CAA":"Q", "CAG":"Q", "CGT":"R", "CGC":"R", "CGA":"R", "CGG":"R",
    "ATT":"I", "ATC":"I", "ATA":"I", "ATG":"M", "ACT":"T", "ACC":"T", "ACA":"T", "ACG":"T",
    "AAT":"N", "AAC":"N", "AAA":"K", "AAG":"K", "AGT":"S", "AGC":"S", "AGA":"R", "AGG":"R",
    "GTT":"V", "GTC":"V", "GTA":"V", "GTG":"V", "GCT":"A", "GCC":"A", "GCA":"A", "GCG":"A",
    "GAT":"D", "GAC":"D", "GAA":"E", "GAG":"E", "GGT":"G", "GGC":"G", "GGA":"G", "GGG":"G",
}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
VALID_IUPAC = set("ACGTRYSWKMBDHVN")


def read_fasta(path):
    records, header, chunks = [], None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line_no, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].split()[0] if line[1:].split() else f"unnamed_{line_no}"
                chunks = []
            elif header is None:
                raise ValueError(f"Sequence data before first FASTA header at line {line_no}")
            else:
                chunks.append(re.sub(r"\s+", "", line))
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    return records


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def repeat_fraction(seq):
    """Approximate low-complexity/tandem-repeat fraction; not an artifact test."""
    n = len(seq)
    if n < 20:
        return 0.0
    flagged = [False] * n
    for m in re.finditer(r"([ACGT])\1{5,}", seq):
        flagged[m.start():m.end()] = [True] * (m.end() - m.start())
    for unit_len in range(2, 16):
        pat = re.compile(rf"([ACGT]{{{unit_len}}})\1{{1,}}(?:[ACGT]{{1,{unit_len-1}}})?")
        for m in pat.finditer(seq):
            if m.end() - m.start() >= unit_len * 2 + 2:
                flagged[m.start():m.end()] = [True] * (m.end() - m.start())
    return round(sum(flagged) / n, 3)


def detect_tandem_monomer(seq):
    """Detect exact whole-contig tandem copies; return monomer only as a review clue."""
    n = len(seq)
    for copies in range(min(10, n // 200), 1, -1):
        if n % copies:
            continue
        unit_len = n // copies
        if 200 <= unit_len <= 1600 and seq == seq[:unit_len] * copies:
            return seq[:unit_len], copies
    return seq, 1


def check_circular_clue(seq, k=25):
    """Report terminal sequence similarity as an assembly clue, never as proof."""
    n = len(seq)
    if n < max(k * 2, 60):
        return "none", ""
    valid = "ACGT"
    for overlap in range(min(k, n // 2), 11, -1):
        prefix, suffix = seq[:overlap], seq[-overlap:]
        if all(c in valid for c in prefix + suffix) and prefix == suffix:
            return "terminal_overlap", f"exact_{overlap}nt_prefix_suffix"
    prefix = seq[:k]
    tail = seq[max(k, n - 120):]
    if all(c in valid for c in prefix) and prefix in tail:
        return "near_end_repeat", f"{k}nt_prefix_repeated_near_3prime"
    kmers = [seq[i:i+21] for i in range(0, n - 20, 7) if set(seq[i:i+21]) <= set(valid)]
    repeated = sum(count >= 2 for count in Counter(kmers).values())
    return ("internal_repeat", f"{repeated}_repeated_21mers") if repeated >= 3 else ("none", "")


def find_orfs(seq, min_aa=50, allow_wrap=False):
    """Find complete ATG-to-stop ORFs; stop-free fragments are never called ORFs."""
    n = len(seq)
    hits = []
    for strand, oriented in (("+", seq), ("-", revcomp(seq))):
        scan = oriented + oriented if allow_wrap else oriented
        for frame in range(3):
            for start in range(frame, min(n, len(scan) - 2), 3):
                if scan[start:start+3] != "ATG":
                    continue
                aa = []
                for pos in range(start, min(start + n, len(scan) - 2), 3):
                    codon = scan[pos:pos+3]
                    if len(codon) != 3 or any(base not in "ACGT" for base in codon):
                        break
                    residue = CODON_TABLE[codon]
                    if residue == "*":
                        if len(aa) >= min_aa:
                            end = (pos + 3) % n or n
                            hits.append({"length": len(aa), "strand": strand,
                                         "frame": frame + 1, "start": start % n + 1,
                                         "end": end, "wrap": int(start + len(aa) * 3 + 3 > n),
                                         "protein": "".join(aa)})
                        break
                    aa.append(residue)
                    if len(aa) >= min_aa and start + len(aa) * 3 + 3 > n and not allow_wrap:
                        break
    hits.sort(key=lambda hit: (-hit["length"], hit["strand"], hit["frame"], hit["start"]))
    return hits


def fold_metrics(seq, contig_id, circular):
    """Parse RNAfold structure dynamically. Folding output is descriptive, not identity evidence."""
    if not has_rnafold or len(seq) > 2500 or not seq or set(seq) - VALID_IUPAC:
        return {"status": "unavailable" if not has_rnafold else "skipped"}
    args = ["RNAfold", "--noPS"] + (["--circ"] if circular else [])
    try:
        res = subprocess.run(args, input=f">{contig_id}\n{seq.replace('T', 'U')}\n",
                             capture_output=True, text=True, timeout=60, check=False)
        if res.returncode != 0:
            return {"status": f"error_exit_{res.returncode}"}
        match = None
        for line in res.stdout.splitlines():
            candidate = re.match(r"^([.()]+)\s+\(\s*([+-]?\d+(?:\.\d+)?)\s*\)$", line.strip())
            if candidate:
                match = candidate
        if not match:
            return {"status": "parse_failed"}
        dot, mfe = match.group(1), float(match.group(2))
        stack, pairs = [], []
        for i, char in enumerate(dot):
            if char == "(":
                stack.append(i)
            elif char == ")" and stack:
                pairs.append((stack.pop(), i))
        pair_positions = {i for pair in pairs for i in pair}
        stems = 0
        max_stem = 0
        pair_set = set(pairs)
        for i, j in pairs:
            if (i - 1, j + 1) not in pair_set:
                length = 1
                while (i + length, j - length) in pair_set:
                    length += 1
                stems += 1
                max_stem = max(max_stem, length)
        return {"status": "ok", "mfe": mfe, "mfe_per_nt": round(mfe / len(seq), 4),
                "pair_fraction": round(len(pair_positions) / max(len(dot), 1), 3),
                "stem_count": stems, "max_stem_nt": max_stem,
                "model": "circular" if circular else "linear"}
    except (OSError, subprocess.TimeoutExpired):
        return {"status": "execution_failed"}


records = read_fasta(fasta_path)
rows = []
for idx, (cid, original_seq) in enumerate(records, 1):
    input_len = len(original_seq)
    if input_len < min_keep:
        continue
    invalid = sorted(set(original_seq) - VALID_IUPAC)
    seq, tandem_copies = detect_tandem_monomer(original_seq)
    length = len(seq)
    ambiguous = sum(base not in "ACGT" for base in seq)
    ambiguity_pct = round(100 * ambiguous / max(length, 1), 2)
    gc = round(100 * (seq.count("G") + seq.count("C")) / max(length, 1), 1)
    rep_frac = repeat_fraction(seq)
    circ_type, circ_detail = check_circular_clue(seq, kmer)
    has_terminal_clue = circ_type in ("terminal_overlap", "near_end_repeat")
    orfs = find_orfs(seq, min_orf_aa, allow_wrap=has_terminal_clue)
    top_orf = orfs[0] if orfs else None
    fold = fold_metrics(seq, f"c{idx}", has_terminal_clue)

    obelisk_band = obelisk_min <= length <= obelisk_max
    viroid_band = viroid_min <= length <= viroid_max
    internal_repeat = circ_type == "internal_repeat"
    high_repeat = rep_frac > max_repeat_frac
    valid_sequence = not invalid and ambiguity_pct <= 10
    if obelisk_band:
        branch = "Obelisk-like exploratory screen"
        signal_count = int(has_terminal_clue) + int(bool(top_orf)) + int(fold.get("status") == "ok")
        if not valid_sequence or high_repeat or tandem_copies > 1:
            tier = "Insufficient evidence / manual review"
            reason = "sequence_quality_or_repeat_flag; inspect before interpretation"
        elif has_terminal_clue and top_orf and fold.get("status") == "ok":
            tier = "Candidate for review"
            reason = "terminal_overlap_clue+complete_ATG_to_stop_ORF+fold_available; not validated"
        elif signal_count:
            tier = "Insufficient evidence / manual review"
            reason = "partial_sequence_features_only"
        else:
            tier = "Insufficient evidence / manual review"
            reason = "no_supporting_signal_detected; absence is not evidence of artifact"
    elif viroid_band:
        branch = "Noncoding viroid-like exploratory screen"
        if not valid_sequence or high_repeat or tandem_copies > 1:
            tier = "Insufficient evidence / manual review"
            reason = "sequence_quality_or_repeat_flag; inspect before interpretation"
        elif has_terminal_clue and fold.get("status") == "ok":
            tier = "Candidate for review"
            reason = "terminal_overlap_clue+fold_available; no ORF required; not validated"
        else:
            tier = "Insufficient evidence / manual review"
            reason = "partial_or_no_sequence_features; ribozyme/read evidence not assessed"
    else:
        branch = "Outside exploratory length bands"
        tier = "Insufficient evidence / manual review"
        reason = "length_outside_configured_bands; not classified as artifact"

    # No evidence source in this FASTA-only prototype can justify an artifact call.
    rows.append({
        "accession": accession, "contig_id": cid, "input_length_nt": input_len,
        "analysis_length_nt": length, "tandem_copies": tandem_copies,
        "gc_pct": gc, "ambiguous_pct": ambiguity_pct,
        "invalid_symbols": ",".join(invalid), "repeat_frac": rep_frac,
        "branch": branch, "circularity_clue": circ_type,
        "circularity_detail": circ_detail, "max_complete_orf_aa": top_orf["length"] if top_orf else 0,
        "orf_summary": (f"{top_orf['strand']}F{top_orf['frame']}:{top_orf['length']}aa;"
                        f"start={top_orf['start']};end={top_orf['end']};wrap={top_orf['wrap']}" if top_orf else "none"),
        "rnafold_status": fold.get("status", "not_run"),
        "rnafold_model": fold.get("model", ""), "rnafold_mfe": fold.get("mfe", ""),
        "rnafold_mfe_per_nt": fold.get("mfe_per_nt", ""),
        "rnafold_pair_fraction": fold.get("pair_fraction", ""),
        "rnafold_stem_count": fold.get("stem_count", ""),
        "rnafold_max_stem_nt": fold.get("max_stem_nt", ""),
        "oblin_homology": "not_assessed", "read_junction_support": "not_assessed",
        "strand_evidence": "not_assessed", "contamination_screen": "not_assessed",
        "tier": tier, "triage_notes": reason,
    })

# Rank review-worthy records without implying confidence or biological validity.
rows.sort(key=lambda r: (r["tier"] != "Candidate for review",
                         r["branch"] == "Outside exploratory length bands",
                         -r["max_complete_orf_aa"], abs(r["analysis_length_nt"] - 1050)))
fieldnames = list(rows[0]) if rows else [
    "accession", "contig_id", "input_length_nt", "analysis_length_nt", "tandem_copies",
    "gc_pct", "ambiguous_pct", "invalid_symbols", "repeat_frac", "branch", "circularity_clue",
    "circularity_detail", "max_complete_orf_aa", "orf_summary", "rnafold_status", "rnafold_model",
    "rnafold_mfe", "rnafold_mfe_per_nt", "rnafold_pair_fraction", "rnafold_stem_count",
    "rnafold_max_stem_nt", "oblin_homology", "read_junction_support", "strand_evidence",
    "contamination_screen", "tier", "triage_notes"
]
tsv_path = os.path.join(out_dir, f"candidate_summary_{accession}.tsv")
with open(tsv_path, "w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

counts = Counter(row["tier"] for row in rows)
print(f"\n=== Preliminary sequence-feature screen: {accession} ===")
print(f"Input FASTA: {fasta_path} ({len(records)} sequences; {len(rows)} >= {min_keep} nt)")
print(f"RNAfold: {'available' if has_rnafold else 'not in PATH'}; Oblin/read/contamination evidence: not assessed")
print("Tiers: " + " | ".join(f"{name}={counts[name]}" for name in
      ("Candidate for review", "Insufficient evidence / manual review", "Likely artifact")))
print(f"Saved table: {tsv_path}")
print("NOTE: This exploratory screen cannot confirm Obelisk/viroid identity or circularity.\n")
for row in rows[:15]:
    print("\t".join(str(row[key]) for key in
          ("contig_id", "analysis_length_nt", "circularity_clue", "max_complete_orf_aa", "tier", "triage_notes")))
if not rows:
    print("No contigs passed the minimum length filter.")
PYEOF
