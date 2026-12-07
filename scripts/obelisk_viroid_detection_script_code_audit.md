# Code Audit: Obelisk / Viroid Detection Script

> **Status:** Major Scientific Limitations (Syntax Checks Passed)  
> **Verdict:** **Do not use** this script yet to generate your final list of Obelisk candidates. While it executes cleanly, it contains several biological and computational flaws that will generate high rates of false positives and false negatives.

I inspected the entire uploaded script (both its Python functions and Bash wrapper) and ran it against a synthetic negative-control sequence to verify its filtering behavior. Currently, the script performs a basic sequence-feature screen rather than a reliable Obelisk-detection workflow.

---

## 1. Does It Actually Detect Viroids?

Whether the script works depends on your biological target. There are two distinct classes of circular RNAs being conflated here:

| Feature | Conventional Plant Viroids | Obelisks |
| :--- | :--- | :--- |
| **Typical Genome Size** | $200\text{--}400\text{ nt}$ | $\sim 1\text{ kb}$ ($733\text{--}1,372\text{ nt}$) |
| **Topology** | Covalently closed circular RNA | Apparently circular RNA assemblies |
| **Coding Capacity** | Generally non-protein-coding | Protein-coding ORFs (Oblin superfamily) |
| **Structural / Catalytic Features** | Some contain self-cleaving ribozymes | Predicted genome-wide rod-like structures |

Your code is heavily tailored toward **Obelisks**. Conventional viroids will generally fail your filtering criteria because they lack protein-coding ORFs and fall well below your $900\text{--}1,300\text{ nt}$ target window.

* **General viroid detection:** ❌ Not suitable.
* **Preliminary Obelisk screening:** ⚠️ Partially suitable, requires substantial revision.
* **Novel Obelisk-like element discovery:** ❌ Not yet sufficiently reliable.

*(Note: Other viroid-like circular RNAs exist—including larger, protein-coding elements—so these two categories should not be treated as an exhaustive taxonomy of all circular viroid-like RNAs.)*

---

## 2. Prioritized Issues & Required Fixes

### Problem 1: The ORF Detector Flags Sequences Without Real ORFs
* **Severity:** 🔴 Critical
* **Location:** Lines `162–190`

**Issue:**  
The function is intended to detect `ATG`-to-stop ORFs, but its fallback branch accepts any long stop-codon-free segment as an ORF—even when no start codon is present:

```python
if m_idx != -1 and (len(segment) - m_idx) >= min_aa:
    orf_aa = segment[m_idx:]
    hits.append((len(orf_aa), strand, frame + 1, "ATG_ORF", len(orf_aa)))
else:
    hits.append((len(segment), strand, frame + 1, "STOP_FREE_FRAG", len(segment)))
```

**Synthetic Negative-Control Test:**  
When tested against an artificial $1,050\text{ nt}$ sequence containing **no `ATG` start codons** and **no stop codons** in Frame 1, the script produced:
* **Sequence Length:** $1,050\text{ nt}$
* **Detected ORF:** $350\text{ aa}$
* **Start Codon:** Absent
* **Circularity Signal:** None
* **Final Classification:** `Putative`

Because of this logic, arbitrary $\sim 1\text{ kb}$ sequences with an open reading frame lacking stop codons are promoted to putative Obelisk candidates.

**Actionable Fix:**
* Separate genuine candidate ORFs from `STOP_FREE_FRAG` intervals; never use stop-free fragments alone to promote candidates.
* Independently record: start codon presence, in-frame stop codon presence, minimum length, and protein-level homology.
* Account for alternative initiation codons and ORFs that wrap across the circular sequence junction.

---

### Problem 2: The Circularity Detector Is Insufficient
* **Severity:** 🔴 Critical
* **Location:** Lines `139–159`

**Issue:**  
Circularity is currently inferred solely by checking for an exact $25\text{ nt}$ match between the $5'$ and $3'$ ends:

```python
if "N" not in prefix and prefix == suffix:
    return "terminal_overlap", f"exact_{k}nt_5p_3p"
```

1. Genuine circular RNA assemblies do not always exhibit an exact $25\text{ nt}$ terminal overlap.
2. Terminal repetitive elements can trigger false positives.
3. Contigs assembled as head-to-tail concatemers (multiple genome copies) are not resolved.
4. No check is performed to verify if raw sequencing reads span the circularization junction.

The original Obelisk discovery workflow (using **VNom**) examined variable terminal $k$-mer overlaps, resolved concatemeric contigs into monomers, and checked for co-occurring positive- and negative-sense contigs within the same sample.

**Actionable Fix:**
* Downgrade terminal overlap from proof of circularity to a preliminary assembly clue.
* Implement explicit concatemer detection and monomerization.
* Require read-mapping support spanning the circularization junction.

---

### Problem 3: `RNAfold` Output Is Mis-Parsed & Uses Linear Folding
* **Severity:** 🔴 Critical
* **Location:** Lines `193–222`

**Issue:**  
The script passes a FASTA file (with a header) to `RNAfold` and assumes the second non-empty line is the secondary structure:

```python
lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
if len(lines) >= 2:
    struct_line = lines[1]
```

In ViennaRNA FASTA output, line 1 is the header (`>seq`), line 2 is the nucleotide sequence, and line 3 is the dot-bracket structure and Minimum Free Energy (MFE). Your regex attempts to parse the nucleotide sequence instead of the structure, causing secondary structure metrics to silently fail or remain empty.

Additionally:
1. The script runs `RNAfold` in default **linear** mode rather than circular mode (`--circ`).
2. Pairing fraction alone cannot distinguish a genome-wide **rod-like** fold from a heavily branched structure.

**Actionable Fix:**
* Parse `RNAfold` stdout dynamically by matching lines starting with dot-bracket characters (`(`, `.`, `)`) followed by the energy value in parentheses.
* Pass `--circ` to `RNAfold` for circular candidates.
* Implement a structural metric (e.g., maximum stem length, hairpin/branch count, or aspect ratio) to verify a rod-like topology.

---

### Problem 4: Length Thresholds Are Too Restrictive
* **Severity:** 🟠 High Priority
* **Location:** Lines `13–18` and `241–254`

**Issue:**  
Hardcoding `TARGET_MIN_LEN=900` and `TARGET_MAX_LEN=1300` excludes documented Obelisks. Published studies have reported verified Obelisks ranging from $733\text{ nt}$ to $1,372\text{ nt}$.

**Actionable Fix:**
* Widen the initial discovery window (e.g., $650\text{--}1,600\text{ nt}$).
* Treat proximity to $\sim 1\text{ kb}$ as a scoring weight rather than a rigid exclusion filter.

---

### Problem 5: Internal Repeats Are Treated as Circularity Evidence
* **Severity:** 🟡 Logic Error
* **Location:** Lines `152–158` and `253`

**Issue:**  
Your circularity function returns `terminal_overlap`, `near_end_repeat`, or `internal_repeat`, and your classifier evaluates:

```python
(in_1kb_band and circ_type != "none")
```

This treats `internal_repeat` as positive evidence for circularity. Internal repeats indicate tandem duplications or assembly artifacts, not circular topology.

**Actionable Fix:**
Split repeat flags into distinct boolean variables and use `has_internal_repeat` to flag sequences for artifact review rather than boosting circularity confidence:

```python
has_terminal_overlap = circ_type == "terminal_overlap"
has_near_end_repeat = circ_type == "near_end_repeat"
has_internal_repeat = circ_type == "internal_repeat"
```

---

### Problem 6: Secondary Structure Metrics Are Unused in Classification
* **Severity:** 🟠 High Priority
* **Location:** Lines `241–267`

**Issue:**  
The script computes MFE, MFE per nucleotide, and base-pairing fraction, yet none of these values are referenced in the final tier assignment. A sequence can be labeled `High-Confidence` without any secondary structure validation, despite genome-wide rod-like folding being a defining hallmark of Obelisks.

**Actionable Fix:**
* Incorporate circular MFE per nucleotide and rod-like structural metrics directly into the candidate scoring and classification logic.

---

### Problem 7: Absence of Oblin Homology or Structural Identification
* **Severity:** 🔴 Critical Biological Omission
* **Location:** Global / ORF Pipeline

**Issue:**  
Detecting a generic $\ge 50\text{ aa}$ ORF does not establish Obelisk identity. The script lacks:
* `BLASTP` or `DIAMOND` searches against known Oblin protein sequences.
* `HMMER` (`hmmsearch`) scans against Oblin profile HMMs.
* Conserved domain or structural similarity checks (e.g., Foldseek / ESMFold) to detect divergent Oblin homologs.

**Actionable Fix:**
* Integrate `hmmsearch` (using Oblin profile HMMs) and `BLASTP`/`DIAMOND` against a curated Oblin database.

---

### Problem 8: No Raw-Read Validation
* **Severity:** 🟠 High Priority
* **Location:** Line `2` (`INPUT_FASTA`)

**Issue:**  
The script only ingests assembled contigs (`transcripts.fasta`). Without mapping the original reads back to the assembly, you cannot verify:
* Reads spanning the circularization junction (discordant/chimeric read support).
* Uniform read depth across the contig.
* Co-occurrence of positive- and negative-sense RNA strands (a key signature of rolling-circle replication used in the original Obelisk discovery pipeline).

**Actionable Fix:**
* Add a read-mapping step (e.g., `minimap2` or `bowtie2` + `samtools`) to quantify junction-spanning reads, coverage evenness, and strand polarity ratios.

---

### Problem 9: Overly Aggressive `Likely Artifact` Classification
* **Severity:** 🟡 Logic Error
* **Location:** Lines `246–267`

**Issue:**  
Any sequence that fails your strict filters is automatically labeled `Likely Artifact`. Genuine Obelisks or viroid-like RNAs may fail initial thresholds due to divergent ORFs, interrupted junction assembly, non-standard length, or ambiguous bases (`N`).

**Actionable Fix:**
Replace the binary pass/artifact logic with three evidence-based tiers:
1. **`Candidate Identified`:** Supported by multiple independent lines of evidence (circularity + rod-like fold + Oblin homology/ORF + read support).
2. **`Insufficient Evidence / Manual Review`:** Displays partial features (e.g., strong rod-like circular RNA with a novel/divergent ORF) requiring closer inspection.
3. **`Likely Artifact`:** Exhibits specific disqualifying traits (e.g., low complexity, tandem internal repeats, host/microbial contamination, or zero junction read support).

---

## 3. Audit Summary Matrix

| Component | Current Status | Required Action |
| :--- | :--- | :--- |
| **Bash / Python Execution** | ✅ Pass | Syntax verified; maintain modular structure |
| **FASTA Parsing** | ⚠️ Basic | Validate IUPAC nucleotide alphabet and handle ambiguous bases (`N`) |
| **ORF Detection** | ❌ Problematic | Separate true `ATG`-to-stop ORFs from stop-free fragments; check circular wrap-around |
| **Circularity Detection** | ❌ Insufficient | Combine terminal $k$-mer overlap with junction-spanning read support |
| **Concatemer Resolution** | ⚠️ Incomplete | Detect tandem genome copies and extract monomeric units |
| **RNAfold Integration** | ❌ Problematic | Fix line-parsing bug and enable `--circ` folding |
| **Rod-Like Structure** | ❌ Missing | Quantify unbranched/rod-like topology rather than pairing fraction alone |
| **Oblin Identification** | ❌ Missing | Add `HMMER` profile searches and `BLASTP`/`DIAMOND` alignment |
| **Strand & Read Evidence** | ❌ Missing | Map raw reads to evaluate junction support and $(+/-)$ strand co-occurrence |
| **Contamination Filtering** | ❌ Missing | Screen against host and common microbial/rRNA databases |
| **Confidence Tiers** | ❌ Misleading | Replace arbitrary rules with multi-evidence classification tiers |

---

## 4. Recommended Pipeline Architecture

To reliably detect both conventional viroids and novel Obelisk-like elements without cross-contamination between their filtering criteria, refactor the prototype into a **two-branch multistage pipeline**:

```text
[Raw Reads + rnaSPAdes Transcripts]
                 │
                 ▼
  1. Sequence QC & Dereplication (Length, GC%, Ambiguity, CD-HIT)
                 │
                 ▼
  2. Circularity & Concatemer Resolution (Terminal k-mers, Monomerization)
                 │
                 ▼
  3. Read-Level Validation (Junction-spanning reads, Depth, +/- Strand ratio)
                 │
         ┌───────┴───────┐
         ▼               ▼
   [Branch A]       [Branch B]
Noncoding Viroids  Obelisk-Like RNAs
 • Length: ~200-600nt  • Length: ~650-1,600nt
 • Circular `--circ`   • Circular `--circ` + Rod-like fold
 • Ribozyme motifs     • 6-frame + wrap-around ORFs
 • No ORF required     • Oblin HMMER / BLASTP / Structure
         │               │
         └───────┬───────┘
                 ▼
  4. Evidence-Based Classification (Candidate / Manual Review / Likely Artifact)
```

---

## 5. Next Steps & Benchmarking Strategy

Before processing your full dataset:

1. **Rename the Current Prototype:** Re-label it from *"Obelisk Detection Pipeline"* to *"Preliminary Obelisk Candidate Screening Prototype"* so its exploratory scope is clear.
2. **Refactor Holistically:** Rewrite the Bash/Python workflow to retain your existing FASTA parsing, GC calculation, and tabular reporting while integrating read mapping, `--circ` folding, and `HMMER`.
3. **Benchmark with Controls:** Measure sensitivity and false-positive rates against three control sets before running on unknown accessions:
   * **Positive Controls:** Published Obelisk reference sequences.
   * **Negative Controls:** Shuffled/synthetic ORFs (like the $1,050\text{ nt}$ test), host transcripts, non-Obelisk circRNAs, and repetitive contigs.
   * **Viroid Controls:** Known conventional plant viroids to validate **Branch A**.