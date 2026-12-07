# Statistical results summary

The full real-data Python run and verifier passed on macOS against the independent reference calculations.

## Section 4

11,067 unique sites, including 594 Malaysian sites. Jarque–Bera p < 0.001 in all three geographical groups; Brown–Forsythe p = 2.3653e-63 (geography), 0.008197 (restricted), 0.020527 (exposure).

## RQ1 — geography

H = 872.219, df = 2, p = 3.982e-190, rank epsilon squared = 0.0788.

| Contrast | Dunn Holm p | Pairwise rank-biserial |
|---|---:|---:|
| MY − Other SEA | 0.001087 | −0.031 |
| MY − Outside SEA | < 0.001 | −0.502 |
| Other SEA − Outside SEA | < 0.001 | −0.396 |

Dunn uses pooled ranks; the accompanying rank-biserial uses only two groups. Direct two-group Mann–Whitney MY vs Other SEA p = 0.2545 (unadjusted), distinct from Dunn's contrast.

| Measure | Full | Restricted |
|---|---:|---:|
| MY mean | 3.48 | 1.84 |
| Non-MY mean | 17.71 | 2.82 |
| Mean difference (pp) | −14.23 | −0.98 |
| Mann–Whitney p | < 0.001 | 0.6837 |
| Rank-biserial | −0.446 | −0.010 |

93.1% reduction in observed mean gap. Restricted 95% spatial mean CI for 1-degree cells: [−1.91, 0.24] pp. Other cell sizes: 0.5 degrees [−1.836, −0.007] (borderline); 2 degrees [−2.076, 0.028]. The restricted mean interval is sensitive to block size.

## RQ2 — correlation contrasts

| Predictor | MY | Other SEA | Outside SEA |
|---|---:|---:|---:|
| SSTA_DHW | 0.070 | 0.295 | 0.369 |
| Turbidity | 0.106 | −0.136 | 0.102 |

| Contrast | Difference | Site 98.75% CI | Spatial 1-degree 98.75% CI |
|---|---:|---|---|
| Heat MY − Other SEA | −0.225 | [−0.354, −0.103] | [−0.504, −0.016] |
| Heat MY − Outside SEA | −0.299 | [−0.411, −0.195] | [−0.575, −0.106] |
| Turbidity MY − Other SEA | 0.242 | [0.114, 0.369] | [−0.135, 0.507] |
| Turbidity MY − Outside SEA | 0.004 | [−0.106, 0.106] | [−0.353, 0.274] |

The full-data heat contrasts exclude zero at all three tested block sizes. Both turbidity contrasts include zero in all three spatial analyses. In the restricted analysis the comparator is ALL non-Malaysian sites, not the two exclusive regional comparisons. Restricted heat difference = −0.075; adjusted 97.5% spatial CI (1 degree) [−0.284, 0.081].

## RQ3 — exposure

| Category | n sites | Mean (%) | Median (%) | SD (pp) |
|---|---:|---:|---:|---:|
| Sheltered | 380 | 2.59 | 0.053 | 7.80 |
| Exposed | 167 | 4.65 | 0.111 | 14.52 |
| Sometimes | 47 | 6.45 | 1.206 | 16.70 |

H = 3.171, df = 2, p = 0.2048, rank epsilon squared = 0.00535. No formal post-hoc tests under the chosen omnibus-first procedure.
