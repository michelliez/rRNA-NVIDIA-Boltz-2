# Rabbit rRNA sequence corrections with NVIDIA BioNeMo Boltz-2

A small, exploratory comparison of the historical 6P5I 28S sequence and the OryCun2.0 consensus, using the corresponding experimental 6GZ5 coordinates as a structural benchmark.

This is a reconstructed, intentionally flat script-based version of the project. The two candidate FASTA sequences are included exactly as verified in the earlier run. The full source sequences and experimental coordinates must be regenerated; no predicted structures or prediction results are included.

## Setup (macOS)

From this folder:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
brew install clustal-omega
cp .env.example .env
```

Edit .env and add your NVIDIA API key. Do not commit it. The hosted API requires no local GPU. The standalone Clustal Omega binary is needed for preprocessing only.

## Reproduce preprocessing

From the project root:

```bash
python prepare_sequences.py
python align_sequences.py
python select_motif.py
python visualize_motif.py
open experimental_motif.html
```

Expected values from the prior local run (not newly measured by this restored archive):

- Historical 6P5I entity 36: 3,594 nt
- Reference RNAcentral URS00009AB771: 5,022 nt
- Experimental 6GZ5 entity 1, label chain A (author chain A2): 3,612 nt
- Biopython: 30 substitutions, Clustal Omega: 54, agreement: 20
- Selected window: reference residues 1897–1997 (101 nt), C4' internal contact fraction 60.18%
- One difference, historical U1947 to consensus C1947 (fragment position 51); experimental sequence matches consensus

The count is an alignment-dependent screen; it is not an exact reproduction of the publication's manually reviewed 47 substitutions. The 101-nt fragment is fixed to preserve the earlier experiment; the selection script verifies its eligibility and reports the screen ranking.

## NVIDIA inference and evaluation

```bash
python predict_motifs.py --smoke-test
# When the hosted endpoint works:
python predict_motifs.py
python evaluate_structures.py
python visualize_motif.py
```

Use --check-endpoint for one diagnostic HTTP request. On the prior run the hosted API returned HTTP 504 with NVCF status errored and error source upstream_status. Do not fabricate results or repeatedly retry a failing endpoint. If one variant succeeds and the other fails, run `python predict_motifs.py --variant corrected` or `--variant historical` as appropriate. Archive existing result directories before rerunning with different settings. Start with one sample to test connectivity; use equal settings and several samples per variant for a meaningful exploratory comparison.

The client saves prediction structures and metadata; our run summaries additionally retain wall-clock time (including network/queue delay) and confidence scores. Evaluation reports global C4' RMSD, the deviation at fragment position 51, and RMSD over positions 46–56 after one global alignment. It saves aligned structures and per-nucleotide deviations for visualization and analysis.

## Preliminary Results

Both 101-nucleotide rRNA variants were predicted using
Boltz-2 on an NVIDIA Tesla T4 GPU and compared against
the experimental cryo-EM structure (PDB: 6GZ5).

| Metric (Å) | Historical | Corrected |
|---|---:|---:|
| Global RMSD | 7.24 | 7.87 |
| Local RMSD | 2.58 | 3.21 |
| Substitution-site deviation | 2.43 | 3.34 |

The historical sequence produced a closer structural
match in this initial experiment. This suggests that
predicted backbone geometry alone may be insufficient
to evaluate single-nucleotide sequence corrections.

These results are preliminary and based on one prediction
per variant. Further sampling and consideration of the
surrounding ribosomal environment are needed.

Inference was performed using standalone Boltz-2 because
the hosted NVIDIA BioNeMo NIM endpoint returned HTTP 504.

## Limitations

The 12-A C4' contact threshold and sequence separation >3 are exploratory screening heuristics. Contacts are counted from each selected residue within the modeled 28S chain, excluding other chains and missing residues; the internal fraction does not prove independent folding. The selected experimental coordinates are derived from a fitted cryo-EM model, not independent sequence evidence. The two variants may differ in model confidence or geometry, but predictions alone cannot establish the correct sequence. Verify residue correspondence and predicted sequence identity before interpreting RMSD. No CPU/GPU speedup is inferred from hosted request latency.

Reference: De et al. (2025), *RNA* 31:781–790, doi:10.1261/rna.080294.124. https://doi.org/10.1261/rna.080294.124
