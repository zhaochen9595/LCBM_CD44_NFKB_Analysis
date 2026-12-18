# Case-level statistical code and evidence — 22 cases

## Scope

This package rebuilds the patient-level immunohistochemistry, agreement, dichotomous, leave-one-case-out and exploratory multiplex immunofluorescence results for the 22-case core cohort. The confirmed final pathology identifier is **2026-30763**. No numerical result changes when the superseded 2026-30762 label is corrected because the underlying records are unchanged.

## Corrections relative to the previously uploaded verification script

- Uses the canonical 22-patient list and excludes duplicate block 2022-31292-2; the earlier script returned 23 cases.
- Computes two-way random-effects, absolute-agreement, single-measurement ICC(2,1), including the observer term.
- Pairs fields by CaseID + marker + field number + repeat occurrence, not worksheet row.
- Uses all recorded evaluable interface fields for p65 classification and accepts N or N+C localisation with IRS >=4, concordantly by both observers.
- Applies post hoc adjudication only to zero-delta cases with concordant raw positive-rate direction toward the interface in both observers, rather than treating every zero delta as enriched.
- Recomputes unrounded mIF H/G and K/J ratios and preserves the exploratory/unadjusted reporting boundary.

## Reproduce

1. Install Python 3 and the packages in `requirements.txt`.
2. Put the three source workbooks in `raw_input/` as described there.
3. From this directory run: `python3 case_level_stats_verify.py` (or `python case_level_stats_verify.py` on Windows).
4. Results are written to `recomputed/`. The supplied actual run is in `outputs/console_verification.txt`.

Optional environment variables `JBO_RAW_DIR` and `JBO_OUTPUT_DIR` can override the input and output directories. The stratified bootstrap uses 1,000,000 resamples with seed 20261217.

The supplied locked CSV files allow inspection of the analysis dataset without distributing the author-held raw workbooks.
