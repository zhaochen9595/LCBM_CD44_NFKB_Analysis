# single-cell archival code and evidence package

## Purpose

This package documents the prior single-cell analyses used in the manuscript. It is an **archival code-and-evidence package**, not a claim that the workflows were rerun during final manuscript preparation. No new console output, timestamp, `sessionInfo()`, statistical result, DOI or execution record has been created.

## Contents

- `code/01_AUCell_full_atlas_sensitivity.R`: historical Sections 0–10 for the full-atlas AUCell analysis, regulon-definition sensitivity, 20 scoring backgrounds and 13-library aggregation.
- `code/02_pySCENIC_alternative_network.R`: historical pySCENIC workflow. The 10,000-cell scoring background contains all 8,195 strict pre-osteoclasts plus 1,805 other cells.
- `code/03_validation_broad_lineage_exploratory_archive.R`: exact historical code blocks for exploratory GSE225209 broad-lineage analysis. It is not a same-parameter replication.
- `historical_outputs/`: verbatim excerpts from the user-supplied historical console-output worksheets, with source line ranges and prior environment information.
- `evidence/核心结果参数证据表.csv`: maps each value to its object, cell definition, regulon set, scoring background, expression layer and manuscript role.
- `evidence/patient_map_GSE266330.csv`: mapping used only for the seven-BM-library cellular-source module; it does not establish that all 8,195 atlas pre-osteoclasts are BM-derived.
- `evidence/文件清单_SHA256.csv`: integrity manifest for package files.

## Manuscript-aligned primary values

- Strict integrated-atlas pre-osteoclast AUCell: CD44–NFKB rho = 0.189; CD44–NFATc1 rho = -0.097.
- Alternative pySCENIC approach: NFKB1 rho = 0.262; NFKB2 rho = 0.112; RELA rho = -0.013.
- Twenty scoring backgrounds: NFKB mean rho = 0.1912 (SD = 0.0008); NFATc1 mean rho = -0.0957 (SD = 0.0010).
- Thirteen-library aggregation: CD44–NFKB rho = -0.2228, permutation P = 0.4676; CD44–NFATc1 rho = -0.6190, P = 0.0259.

## Values that must not be substituted into the primary analysis

The 0.216/0.012 results arose from 9,789 broadly defined “PreOsteoclast” cells, different regulons and potentially a different expression layer. The 0.248 result concerned a simplified pre-osteoblast compartment. The 0.156/-0.374 validation values used module scores rather than AUCell. The 0.1723/-0.0685 values belonged to a later workflow with different gene sets. These are documented to prevent accidental mixing, not to create a new evidence loop.

## Statistical boundaries

Cell-level Spearman coefficients are descriptive effect sizes. Thousands of cells are not thousands of independent patients. Cell-level P values in the historical logs must not be presented as patient-level evidence. The 20 scoring-background iterations retain every pre-osteoclast and are not patient bootstraps or cell resampling. pySCENIC is an alternative computational method on the same underlying data, not independent external validation. The broad GSE225209 analysis uses different cell and regulon definitions and remains exploratory.

## Reuse

Original local paths are retained for provenance, except for repair of two obvious missing opening quotes in `base_path`. No analytical parameter was changed. Update paths and inspect all inputs before any future run. The scripts were not executed in the current preparation environment; successful execution is not claimed.
