# LNA GapmeR Designer for circRNA Knockdown

## 1. Purpose

This document describes a software workflow for designing **LNA GapmeR antisense oligonucleotides** for **circRNA knockdown**.

The main goal is to design oligos that:

- specifically target the **back-splice junction, BSJ**
- efficiently induce RNase H-mediated degradation
- minimize knockdown of the linear host transcript
- reduce transcriptome-wide off-target risk
- provide practical experimental controls and validation suggestions

---

## 2. Biological Rationale

Most circRNAs share their exon sequence with the corresponding linear host transcript.  
Therefore, the most specific region for circRNA knockdown is the **back-splice junction**.

A high-quality circRNA LNA GapmeR should:

1. Span the BSJ.
2. Have enough nucleotides on both sides of the junction.
3. Use a RNase H-compatible gapmer architecture.
4. Avoid strong complementarity to the linear host transcript.
5. Avoid near-perfect off-targets in other transcripts.
6. Have acceptable GC content, Tm, sequence complexity, and manufacturability.

---

## 3. Input Requirements

### 3.1 Minimal Required Input

```yaml
circRNA_id: "circGENE_001"
species: "human"
genome_build: "hg38"
host_gene: "GENE"
bsj_sequence: "AAAGTCAAGTCTGAAAAG|CAAGACTACAAGGACCAC"
```

The `|` symbol marks the BSJ. 

Recommended BSJ input:

```text
18 nt upstream side | 18 nt downstream side
```

Example:

```text
exon_downstream_end | exon_upstream_start
```

For a circRNA derived from exon 2 and exon 4, the BSJ sequence may look like:

```text
end_of_exon4 | start_of_exon2
```

---

### 3.2 Optional Input

```yaml
linear_host_transcripts_fasta: "host_gene_transcripts.fa"
transcriptome_fasta: "gencode_transcripts.fa"
genome_fasta: "hg38.fa"
snp_vcf: "common_snps.vcf"
forbidden_regions:
  - start: 12
    end: 18
known_rbp_binding_sites: "rbp_sites.bed"
known_mirna_binding_sites: "mirna_sites.bed"
```

---

## 4. High-Level Workflow

```text
Load input
   |
   v
Validate BSJ sequence
   |
   v
Generate BSJ-spanning candidate target windows
   |
   v
Convert target windows into antisense GapmeR candidates
   |
   v
Assign LNA/DNA gapmer architecture
   |
   v
Calculate sequence features
   |
   v
Apply hard filters
   |
   v
Check host linear transcript specificity
   |
   v
Run transcriptome off-target search
   |
   v
Score candidates
   |
   v
Design controls
   |
   v
Export report and design table
```

---

## 5. Candidate Window Generation

### 5.1 Candidate Lengths

Default oligo lengths:

```yaml
candidate_lengths:
  - 16
  - 18
  - 20
```

Recommended default:

```yaml
default_length: 18
```

---

### 5.2 BSJ Balance

Each candidate should span the BSJ.

For an 18-mer, preferred designs include:

```text
9 nt left of BSJ + 9 nt right of BSJ
10 nt left of BSJ + 8 nt right of BSJ
8 nt left of BSJ + 10 nt right of BSJ
11 nt left of BSJ + 7 nt right of BSJ
7 nt left of BSJ + 11 nt right of BSJ
```

Recommended parameters:

```yaml
min_nt_each_side_of_bsj: 5
preferred_nt_each_side_of_bsj: 8-10
reject_if_any_side_less_than: 5
```

---

### 5.3 Candidate Window Pseudocode

```python
def generate_bsj_windows(left_seq, right_seq, lengths, min_each_side=5):
    windows = []

    for length in lengths:
        for left_len in range(min_each_side, length - min_each_side + 1):
            right_len = length - left_len

            target = left_seq[-left_len:] + right_seq[:right_len]

            windows.append({
                "target_sequence": target,
                "length": length,
                "left_nt": left_len,
                "right_nt": right_len,
                "bsj_position": left_len
            })

    return windows
```

---

## 6. Antisense Conversion

GapmeRs should be antisense to the circRNA target sequence.

Example:

```text
Target RNA:      5'-AGCUAAGGCUAAGCUAAG-3'
Antisense DNA:   3'-TCGATTCCGATTCGATTC-5'
Order sequence:  5'-CTTAGCTTAGCCTTAGCT-3'
```

Software should output both:

```yaml
target_sequence: "AGCUAAGGCUAAGCUAAG"
antisense_order_sequence: "CTTAGCTTAGCCTTAGCT"
```

---

## 7. LNA GapmeR Architecture Module

### 7.1 Default Architectures

```yaml
gapmer_architectures:
  - name: "3-10-3"
    total_length: 16
    left_lna: 3
    dna_gap: 10
    right_lna: 3

  - name: "3-12-3"
    total_length: 18
    left_lna: 3
    dna_gap: 12
    right_lna: 3

  - name: "4-10-4"
    total_length: 18
    left_lna: 4
    dna_gap: 10
    right_lna: 4

  - name: "4-12-4"
    total_length: 20
    left_lna: 4
    dna_gap: 12
    right_lna: 4
```

Recommended first-pass designs:

```yaml
primary_architectures:
  - "3-12-3"
  - "4-10-4"
```

---

### 7.2 Backbone

Default:

```yaml
backbone: "phosphorothioate"
```

Use PS linkages across the oligo unless the vendor recommends otherwise.

---

### 7.3 Output Notation

Suggested notation:

```text
+ = LNA base
* = phosphorothioate linkage
plain base = DNA base
```

Example 3-12-3 design:

```text
+A*+C*+G*T*A*C*G*T*A*C*G*T*A*C*+G*+T*+A
```

---

## 8. Feature Calculation

For each candidate, calculate the following:

| Feature | Purpose |
|---|---|
| Length | Check compatible oligo size |
| GC content | Avoid too weak or too sticky designs |
| BSJ balance | Ensure junction specificity |
| LNA architecture | Check RNase H-compatible design |
| Tm estimate | Estimate binding strength |
| Homopolymer length | Avoid synthesis and specificity problems |
| Dinucleotide repeats | Avoid low-complexity sequence |
| Self-complementarity | Avoid hairpins and dimers |
| Linear host match | Avoid host mRNA knockdown |
| Transcriptome off-targets | Avoid other genes |
| SNP overlap | Avoid sample-dependent loss of binding |
| Forbidden region overlap | Avoid user-defined regions |

---

## 9. Recommended Hard Filters

Reject a candidate if any of the following are true:

```yaml
hard_filters:
  contains_ambiguous_base: true
  gc_content_less_than: 35
  gc_content_greater_than: 65
  homopolymer_greater_than: 4
  nt_on_either_side_of_bsj_less_than: 5
  full_length_match_to_linear_host: true
  contiguous_match_to_linear_host_greater_or_equal: 14
  exact_transcriptome_offtarget_greater_than: 0
```

---

## 10. Recommended Soft Filters

Penalize but do not automatically reject:

```yaml
soft_filters:
  gc_content_outside_preferred_range: "40-60"
  high_self_complementarity: true
  strong_predicted_secondary_structure: true
  common_snp_overlap: true
  repeated_7mer_seed: true
  more_than_two_near_perfect_transcriptome_hits: true
  immune_stimulatory_motif: true
```

---

## 11. Host Transcript Specificity Module

This is the most important module for circRNA design.

### 11.1 Goal

Determine whether the GapmeR may also bind:

- linear host mRNA
- host pre-mRNA
- alternative transcript isoforms
- overlapping genes

### 11.2 Suggested Checks

```yaml
linear_host_specificity:
  reject_full_length_match: true
  reject_contiguous_match_greater_or_equal: 14
  penalize_contiguous_match_greater_or_equal: 11
  check_all_host_isoforms: true
  check_pre_mrna_if_available: true
```

### 11.3 Interpretation

| Result | Action |
|---|---|
| Full-length match to host transcript | Reject |
| >=14 nt contiguous host match | Reject |
| 11-13 nt contiguous host match | Penalize |
| Match only across artificial BSJ | Accept |
| No meaningful host match | High priority |

---

## 12. Transcriptome Off-Target Module

### 12.1 Recommended Tools

The software can support multiple backends:

```yaml
offtarget_backends:
  - bowtie
  - blastn-short
  - minimap2
  - parasail
  - custom_kmer_search
```

### 12.2 Suggested Search Rules

For each antisense candidate:

1. Convert to target-binding sequence.
2. Search against transcriptome.
3. Report exact matches.
4. Report near-perfect matches with 1-2 mismatches.
5. Penalize exonic matches.
6. Penalize hits in highly expressed genes, if expression data is available.

Example configuration:

```yaml
offtarget_search:
  max_mismatches: 2
  report_exact_matches: true
  report_near_matches: true
  penalize_exonic_hits: true
  penalize_coding_gene_hits: true
```

---

## 13. Scoring System

Each candidate receives a score from 0 to 100.

### 13.1 Suggested Weights

| Component | Weight |
|---|---:|
| BSJ-centered design | 25 |
| Linear host specificity | 20 |
| GapmeR architecture quality | 15 |
| GC/Tm quality | 15 |
| Transcriptome off-target profile | 15 |
| Sequence complexity | 5 |
| SNP / forbidden-region avoidance | 5 |

Total:

```text
100
```

---

### 13.2 Example Scoring Formula

```python
final_score = (
    0.25 * bsj_score +
    0.20 * host_specificity_score +
    0.15 * architecture_score +
    0.15 * gc_tm_score +
    0.15 * offtarget_score +
    0.05 * complexity_score +
    0.05 * snp_score
)
```

---

### 13.3 Example BSJ Score

```python
def score_bsj_balance(left_nt, right_nt, length):
    min_side = min(left_nt, right_nt)

    if min_side < 5:
        return 0

    if 8 <= left_nt <= 10 and 8 <= right_nt <= 10:
        return 100

    if min_side >= 7:
        return 80

    if min_side >= 5:
        return 60

    return 0
```

---

## 14. Candidate Recommendation Categories

### Strong Candidate

```yaml
criteria:
  final_score: ">= 80"
  linear_host_risk: "low"
  transcriptome_offtarget_risk: "low"
  bsj_balance: "good"
```

### Medium Candidate

```yaml
criteria:
  final_score: "60-79"
  linear_host_risk: "acceptable"
  manual_review_required: true
```

### Reject

```yaml
criteria:
  final_score: "< 60"
  or:
    - poor_bsj_balance
    - high_linear_host_risk
    - high_transcriptome_offtarget_risk
    - poor_sequence_complexity
```

---

## 15. Control Design Module

### 15.1 Non-Targeting Control

Use a vendor-provided non-targeting LNA GapmeR control when possible.

Output:

```yaml
non_targeting_control:
  source: "vendor"
  required: true
```

---

### 15.2 Mismatch Control

Generate a mismatch control from the top candidate.

Recommended rules:

```yaml
mismatch_control:
  number_of_mismatches: 4-5
  preserve_length: true
  preserve_gc_content: true
  preserve_gapmer_architecture: true
  avoid_new_transcriptome_offtargets: true
  avoid_mutating_all_bases_on_one_side_of_bsj: true
```

Example:

```text
Original:  ACGTACGTACGTACGT
Mismatch: ACGTTCGAACTTACGT
```

---

### 15.3 Second Independent GapmeR

For functional validation, recommend at least two independent BSJ-targeting GapmeRs.

```yaml
independent_gapmer:
  minimum_shift_from_primary: 2
  preferred_shift_from_primary: 3-5
```

---

## 16. Output Files

### 16.1 Main Candidate Table

```text
circRNA_id
candidate_id
rank
target_sequence
antisense_order_sequence
gapmer_notation
architecture
length
gc_content
bsj_left_nt
bsj_right_nt
tm_estimate
linear_host_risk
linear_host_max_contiguous_match
transcriptome_exact_hits
transcriptome_near_hits
snp_overlap
hard_filter_status
final_score
recommendation
```

---

### 16.2 Rejected Candidate Table

```text
candidate_id
target_sequence
antisense_order_sequence
rejection_reason
gc_content
bsj_left_nt
bsj_right_nt
linear_host_max_contiguous_match
offtarget_summary
```

---

### 16.3 Control Table

```text
control_id
control_type
derived_from_candidate
sequence
gapmer_notation
architecture
notes
```

---

### 16.4 Summary Report

```text
1. Input summary
2. BSJ sequence
3. Candidate generation settings
4. Top recommended GapmeRs
5. Linear host transcript specificity summary
6. Transcriptome off-target summary
7. Control GapmeRs
8. Wet-lab validation suggestions
9. Warnings
```

---

## 17. Recommended Wet-Lab Validation Output

For each circRNA, the software should recommend:

```yaml
wet_lab_validation:
  gapmers_to_order:
    primary_gapmers: 2
    backup_gapmers: 2
    mismatch_control: 1
    non_targeting_control: 1

  screening_concentrations:
    - 10 nM
    - 25 nM
    - 50 nM

  screening_timepoints:
    - 24 h
    - 48 h
    - 72 h

  readouts:
    - circRNA RT-qPCR using divergent or BSJ-spanning primers
    - linear host transcript RT-qPCR using convergent primers
    - host protein level if antibody is available
    - cell viability
    - innate immune markers
```

Recommended immune/toxicity markers:

```yaml
toxicity_and_immune_markers:
  - cell_viability
  - IFNB1
  - ISG15
  - OAS1
  - IL6
```

---

## 18. CLI Design

### 18.1 Single circRNA Mode

```bash
circ-lna-design \
  --circ-id circGENE_001 \
  --host-gene GENE \
  --bsj-seq "AGCUAAGGCUAAGCUAAGCU|UACCGGAUUCGAUACCGGAU" \
  --species human \
  --genome-build hg38 \
  --outdir results/circGENE_001/
```

---

### 18.2 With Off-Target Search

```bash
circ-lna-design \
  --circ-id circGENE_001 \
  --host-gene GENE \
  --bsj-seq bsj_sequence.fa \
  --host-transcripts host_gene.fa \
  --transcriptome gencode.v44.transcripts.fa \
  --genome hg38.fa \
  --snp common_snps.vcf \
  --outdir results/circGENE_001/
```

---

### 18.3 Batch Mode

```bash
circ-lna-design batch \
  --input circRNA_list.tsv \
  --transcriptome gencode.v44.transcripts.fa \
  --genome hg38.fa \
  --outdir lna_batch_results/
```

---

## 19. Python API Design

```python
from circ_lna_designer import DesignConfig, design_gapmers

config = DesignConfig(
    candidate_lengths=[16, 18, 20],
    architectures=["3-10-3", "3-12-3", "4-10-4", "4-12-4"],
    min_nt_each_side_of_bsj=5,
    gc_min=35,
    gc_max=65,
    max_homopolymer=4,
    reject_linear_exact_match_len=14,
    max_offtarget_mismatches=2,
)

result = design_gapmers(
    circRNA_id="circGENE_001",
    host_gene="GENE",
    bsj_sequence="AGCUAAGGCUAAGCUAAGCU|UACCGGAUUCGAUACCGGAU",
    transcriptome_fasta="gencode.fa",
    host_transcripts_fasta="host_gene.fa",
    config=config,
)

result.write_tables("results/")
result.write_report("results/report.md")
```

---

## 20. Suggested Internal Data Model

### 20.1 GapmerCandidate

```python
from dataclasses import dataclass

@dataclass
class GapmerCandidate:
    circRNA_id: str
    candidate_id: str
    target_sequence: str
    antisense_order_sequence: str
    gapmer_notation: str
    architecture: str
    length: int
    bsj_position: int
    left_nt: int
    right_nt: int
    gc_content: float
    tm_estimate: float | None
    homopolymer_max: int
    linear_host_max_contiguous_match: int
    transcriptome_exact_hits: int
    transcriptome_near_hits: int
    snp_overlap: bool
    hard_filter_status: str
    rejection_reasons: list[str]
    final_score: float
    recommendation: str
```

---

### 20.2 DesignConfig

```python
@dataclass
class DesignConfig:
    candidate_lengths: list[int]
    architectures: list[str]
    min_nt_each_side_of_bsj: int = 5
    preferred_left_right_range: tuple[int, int] = (8, 10)
    gc_min: float = 35
    gc_max: float = 65
    preferred_gc_min: float = 40
    preferred_gc_max: float = 60
    max_homopolymer: int = 4
    reject_linear_exact_match_len: int = 14
    penalize_linear_exact_match_len: int = 11
    max_offtarget_mismatches: int = 2
```

---

## 21. Suggested Software Modules

```text
circ_lna_designer/
  __init__.py
  cli.py
  config.py
  io.py
  sequence.py
  candidate_generator.py
  antisense.py
  gapmer_architecture.py
  feature_calculator.py
  host_specificity.py
  offtarget.py
  snp.py
  scoring.py
  controls.py
  report.py
  visualization.py
  tests/
```

---

## 22. Minimal End-to-End Pseudocode

```python
def design_gapmers(circRNA_id, host_gene, bsj_sequence, config):
    parsed = parse_bsj_sequence(bsj_sequence)

    validate_bsj(parsed)

    candidate_windows = generate_bsj_windows(
        left_seq=parsed.left,
        right_seq=parsed.right,
        lengths=config.candidate_lengths,
        min_each_side=config.min_nt_each_side_of_bsj,
    )

    candidates = []

    for window in candidate_windows:
        antisense = reverse_complement_rna_to_dna(window.target_sequence)

        for architecture in get_compatible_architectures(
            length=window.length,
            architectures=config.architectures,
        ):
            candidate = build_candidate(
                circRNA_id=circRNA_id,
                host_gene=host_gene,
                target_window=window,
                antisense_sequence=antisense,
                architecture=architecture,
            )

            calculate_basic_features(candidate)

            if fails_hard_filters(candidate, config):
                candidate.recommendation = "reject"
                continue

            check_linear_host_specificity(candidate)
            search_transcriptome_offtargets(candidate)
            check_snp_overlap(candidate)

            candidate.final_score = score_candidate(candidate, config)
            candidate.recommendation = classify_candidate(candidate)

            candidates.append(candidate)

    ranked = rank_candidates(candidates)
    controls = design_controls(ranked)

    return DesignResult(
        candidates=ranked,
        controls=controls,
        top_recommendations=ranked[:4],
    )
```

---

## 23. Warnings and Error Messages

### 23.1 Poor BSJ Input

```text
ERROR: BSJ sequence must contain exactly one "|" character.
```

```text
ERROR: At least 20 nt sequence on each side of the BSJ is recommended.
```

---

### 23.2 Host Transcript Risk

```text
WARNING: Candidate G3 has a 15-nt contiguous match to the linear host transcript.
Recommendation: Reject or manually inspect this candidate.
```

---

### 23.3 Low Candidate Availability

```text
WARNING: Fewer than two strong candidates were found.
Recommendation: Try longer BSJ flanking sequence, manually inspect medium candidates, or consider Cas13 BSJ-targeting validation.
```

---

## 24. Alternative Strategy Recommendation

If no strong LNA GapmeR candidate is found, the software should recommend alternatives.

| Method | When to Recommend |
|---|---|
| Cas13d / CasRx | No clean LNA GapmeR candidates, need strong BSJ specificity |
| siRNA | Low-cost preliminary screen only |
| shRNA | Stable knockdown needed, but specificity risk accepted |
| CRISPR deletion | Study circRNA biogenesis, not simple knockdown |
| Steric-blocking ASO | Need to block miRNA/RBP interaction without degrading circRNA |

---

## 25. Practical Default Settings

Recommended default configuration:

```yaml
default_config:
  candidate_lengths:
    - 16
    - 18
    - 20

  architectures:
    - "3-10-3"
    - "3-12-3"
    - "4-10-4"
    - "4-12-4"

  min_nt_each_side_of_bsj: 5
  preferred_nt_each_side_of_bsj: "8-10"

  gc_min: 35
  gc_max: 65
  preferred_gc_min: 40
  preferred_gc_max: 60

  max_homopolymer: 4

  host_specificity:
    reject_full_length_linear_host_match: true
    reject_contiguous_linear_host_match_gte: 14
    penalize_contiguous_linear_host_match_gte: 11

  offtarget:
    max_mismatches: 2
    reject_exact_transcriptome_hits: true
    penalize_near_transcriptome_hits: true

  output:
    top_candidates: 4
    mismatch_controls: 1
    include_wetlab_validation: true
```

---

## 26. Minimum Viable Product

The MVP version should support:

1. BSJ sequence input with `|`.
2. Candidate generation for 16/18/20-mers.
3. Reverse-complement antisense conversion.
4. LNA GapmeR architecture assignment.
5. GC and homopolymer filtering.
6. BSJ balance scoring.
7. Host transcript exact-match checking.
8. Candidate ranking.
9. TSV output.
10. Markdown report output.

MVP does not need full genome-scale off-target prediction, but the design should allow adding it later.

---

## 27. Future Extensions

Possible future modules:

```yaml
future_extensions:
  - LNA-adjusted Tm model
  - RNA accessibility prediction using RNAplfold
  - cell-type-specific expression-weighted off-target scoring
  - automatic circRNA annotation import from circBase, circAtlas, CIRCpedia, or circBank
  - primer design for circRNA and linear host validation
  - Cas13 guide RNA design module
  - vendor-specific order format export
  - automated PDF/HTML report generation
  - integration with Snakemake or Nextflow
```

---

## 28. Final Recommended Design Philosophy

The software should not simply return the most potent predicted GapmeR.

Instead, it should prioritize:

```text
circRNA specificity > linear host transcript safety > off-target profile > knockdown potency
```

Best final recommendation:

```text
Order 2 top-ranked independent BSJ-spanning LNA GapmeRs,
1 mismatch control,
and 1 non-targeting control.
Validate circRNA knockdown and linear host transcript preservation before interpreting phenotype.
```
