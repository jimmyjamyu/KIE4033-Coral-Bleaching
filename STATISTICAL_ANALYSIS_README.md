# Statistical analysis

Site-level inference for KIE4033 Assignment 1, using the existing processed coral bleaching datasets.

## Execution

From the repository root, with the dependencies in `requirements.txt` installed:

```bash
python test_statistical_analysis.py
python statistical_analysis.py
python verify_results.py
```

## Outputs

- `outputs/statistical/results.json`: diagnostics, test statistics, effect sizes and confidence intervals, with input hashes and package versions.
- `outputs/statistical/independent_verification.json`: independently calculated reference values.
- `REPORT_NUMERICAL_CHECK.md`: report results summary.

## Methods

- **RQ1:** Kruskal–Wallis, Dunn–Holm, Mann–Whitney U sensitivity analysis.
- **RQ2:** Spearman correlations using complete-pair site means and bootstrap correlation contrasts.
- **RQ3:** Kruskal–Wallis across Malaysian exposure categories. Formal post-hoc tests are conditional on the omnibus test.
- **Diagnostics:** Jarque–Bera and median-centred Levene (Brown–Forsythe).
- **Effect sizes:** rank epsilon squared (H/(N−1)), rank-biserial correlation and differences in Spearman correlation.
- **Sensitivity:** Reef Check surveys from 2003–2019 and joint spatial resampling of occupied 0.5°, 1° and 2° latitude–longitude cells.

Each bootstrap uses 5,000 replicates. Site resampling uses seed 4033, and each spatial block size uses seed 904033. The portable 32-bit LCG reproduces the independent reference draws. Weighted Spearman ranks are recalculated in each resample. Mean intervals are unadjusted 95% intervals. Bonferroni-adjusted correlation intervals are 99.1667% (six within-region associations), 98.75% (four full-data contrasts) and 97.5% (two restricted contrasts).

The spatial bootstrap is an exploratory sensitivity analysis, not a spatial correction of rank-test p-values. Latitude–longitude cells vary in physical width. Spatial stationarity and dependence range were not verified.

## Verification

The full real-data Python run and automated verification passed on the local macOS environment, matching the independent reference calculations. The original EDA and processed datasets are unchanged.
