# Investigating the Capabilities and Limitations of Boltz-2 for Rabbit rRNA Sequence Validation

This project investigates whether AI-based structure prediction can distinguish historical rRNA sequence errors from corrected sequences by comparing predicted structures against experimental cryo-EM coordinates.

It extends my previous research on rabbit ribosomal RNA sequence corrections using Boltz-2, NVIDIA BioNeMo NIM, Biopython, and Clustal Omega.

## Experimental Workflow

```mermaid
flowchart TD
    A["6P5I historical sequence (U1947)"] --> C["Boltz-2 structure prediction"]
    B["Broad OryCun2.0 reference (C1947)"] --> D["Boltz-2 structure prediction"]
    C --> E["Structural superposition and RMSD"]
    D --> E
    F["6GZ5 experimental cryo-EM structure"] --> E
    E --> G["Global and local structural comparison"]
```

| Data source | Purpose |
|---|---|
| 6P5I | Historical rabbit 28S rRNA sequence |
| Broad OryCun2.0 | Corrected reference sequence |
| 6GZ5 | Experimental 3D structural benchmark |

The selected experimental region in 6GZ5 matches the corrected OryCun2.0 sequence.

## Setup (macOS)

From the project root:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
brew install clustal-omega
cp .env.example .env
```

Add your NVIDIA API key to `.env`. Do not commit this file.

The hosted NVIDIA NIM API does not require a local GPU. Clustal Omega is required for sequence preprocessing.

## Sequence Alignment and Fragment Selection

```bash
python prepare_sequences.py
python align_sequences.py
python select_motif.py
python visualize_motif.py
open experimental_motif.html
```

| Parameter | Value |
|---|---:|
| Historical 6P5I entity 36 | 3,594 nt |
| Reference RNAcentral URS00009AB771 | 5,022 nt |
| Experimental 6GZ5 entity 1 | 3,612 nt |
| Biopython substitutions | 30 |
| Clustal Omega substitutions | 54 |
| Agreed substitutions | 20 |
| Selected reference region | 1897–1997 |
| Fragment length | 101 nt |
| Internal contact fraction | 60.18% |
| Selected substitution | U1947 → C1947 |

### Fragment Selection Methodology

1. **Sequence retrieval:** The historical 28S rRNA sequence was retrieved from PDB entry 6P5I (entity 36). The Broad Institute OryCun2.0 reference sequence was retrieved from RNAcentral (URS00009AB771). The experimental sequence and atomic coordinates were obtained from PDB entry 6GZ5.

2. **Sequence alignment:** The historical and reference sequences were aligned independently using Biopython global pairwise alignment and Clustal Omega. Only substitutions identified by both methods at identical aligned positions were retained, resulting in 20 candidate substitutions.

3. **Candidate generation:** Windows of 31, 41, 61, 81, and 101 nucleotides were generated around each agreed substitution.

4. **Candidate filtering:** Windows containing alignment gaps, nonconsecutive residue mappings, or missing experimental C4' coordinates were excluded.

5. **Structural screening:** For each remaining window, C4' contacts were identified using the experimental 6GZ5 coordinates. Two residues were considered in contact if their C4' atoms were less than 12 Å apart and their sequence positions differed by more than three nucleotides.

6. **Fragment ranking:** The internal contact fraction was calculated as the proportion of contacts involving residues in the window whose partner residues were also inside the window. Higher values indicate greater structural connectivity within the fragment and potentially less dependence on surrounding rRNA.

7. **Fragment selection and verification:** The highest-ranked window spanned reference positions 1897–1997 (101 nt), with an internal contact fraction of 60.18%. The historical and corrected fragments differed only at position 1947 (U → C). The experimental fragment sequence matched the corrected OryCun2.0 reference.

The contact fraction is a structural screening heuristic and does not establish that the isolated fragment folds independently of the surrounding ribosome.

The substitution counts are alignment-dependent and are not an exact reproduction of the manually curated discrepancies reported in the original publication.

## NVIDIA BioNeMo NIM

The project includes an inference pipeline using NVIDIA's hosted Boltz-2 NIM.

```bash
python predict_motifs.py --smoke-test
python predict_motifs.py
python evaluate_structures.py
```

The hosted endpoint returned HTTP 504 with NVCF status `errored` and error source `upstream_status` during testing.

Endpoint diagnostics can be performed using:

```bash
python predict_motifs.py --check-endpoint
```

Because the hosted endpoint did not return successful predictions, standalone Boltz-2 was used to complete the preliminary experiment.

## Standalone Boltz-2 Inference

Inference was performed on an NVIDIA Tesla T4 GPU using Kaggle.

| Parameter | Setting |
|---|---|
| Model | Boltz-2 v2.2.1 |
| Python | 3.11 |
| Recycling steps | 3 |
| Sampling steps | 50 |
| Fragment length | 101 nt |
| Output format | mmCIF |

Two experiments were performed:

1. One prediction per sequence variant.
2. Five diffusion samples per sequence variant.

Identical inference settings were used for both sequence variants within each experiment.

## Structural Evaluation

Predicted structures are superimposed onto the experimental 6GZ5 fragment using least-squares alignment of corresponding C4' atoms.

Three metrics are calculated:

- **Global RMSD:** Structural deviation across all 101 nucleotides.
- **Local RMSD:** Structural deviation across the 11 nucleotides surrounding the substitution.
- **Substitution-site deviation:** Distance between predicted and experimental C4' atoms at the substituted nucleotide.

All metrics are calculated following a single global structural alignment.

## Results

### Experiment 1: Single Prediction

| Metric (Å) | Historical | Corrected |
|---|---:|---:|
| Global RMSD | 7.24 | 7.87 |
| Local RMSD | 2.58 | 3.21 |
| Substitution-site deviation | 2.43 | 3.34 |

The historical sequence produced a closer structural match across all three metrics in the initial experiment. Additional predictions were generated to investigate whether this observation persisted across multiple samples.

### Experiment 2: Five Predictions per Variant

Values are reported as mean ± sample standard deviation.

| Metric (Å) | Historical | Corrected |
|---|---:|---:|
| Global RMSD | 8.06 ± 1.61 | 7.23 ± 0.33 |
| Local RMSD | 3.24 ± 1.64 | 3.08 ± 1.27 |
| Substitution-site deviation | 2.64 ± 1.32 | 2.85 ± 1.05 |

```mermaid
xychart-beta
    title "Global RMSD Across Boltz-2 Predictions"
    x-axis ["H0", "H1", "H2", "H3", "H4", "C0", "C1", "C2", "C3", "C4"]
    y-axis "RMSD (Angstroms)" 0 --> 12
    bar [7.24, 7.19, 7.24, 7.69, 10.92, 6.80, 7.29, 7.31, 7.68, 7.08]
```

H = historical sequence; C = corrected sequence.

```mermaid
xychart-beta
    title "Substitution-Site Deviation Across Predictions"
    x-axis ["H0", "H1", "H2", "H3", "H4", "C0", "C1", "C2", "C3", "C4"]
    y-axis "C4' Deviation (Angstroms)" 0 --> 6
    bar [2.45, 2.11, 1.72, 1.96, 4.95, 1.40, 4.09, 2.64, 3.64, 2.46]
```

The corrected sequence produced a lower average global RMSD and less variability across the five predictions. However, the difference in mean global RMSD was influenced by one historical prediction with a global RMSD of 10.92 Å.

The historical and corrected median global RMSDs were similar, at 7.24 Å and 7.29 Å, respectively. The historical sequence also produced a slightly lower mean substitution-site deviation.

## Discussion

Although the corrected sequence produced a lower mean global RMSD, neither sequence consistently produced a closer structural match at the substitution site.

Both variants exhibited substantial prediction variability, suggesting that model prediction error may obscure the structural effects of a single-nucleotide substitution.

Given the limited sample size, these results should be interpreted as preliminary observations rather than evidence of a systematic difference between the two sequence variants. Further evaluation should include additional samples, independent random seeds, and base-pair geometry analysis.

## Limitations

- The isolated RNA fragment lacks interactions with surrounding ribosomal RNA and proteins.
- Internal contact fraction is an exploratory screening heuristic, not a measure of structural stability.
- C4' RMSD measures backbone geometry rather than nucleotide identity or base-pair accuracy.
- Five diffusion samples provide a limited assessment of prediction variability and are not independent random-seed experiments.
- The experimental coordinates are derived from a fitted cryo-EM model and do not constitute independent sequence evidence.
- Standalone Boltz-2 results should not be interpreted as NVIDIA NIM performance measurements.

Further experiments could investigate additional rRNA substitutions, prediction confidence, base-pair geometry, and the effects of including surrounding structural context.

## Reference

De et al. (2025). RNA, 31:781–790.

https://doi.org/10.1261/rna.080294.124
