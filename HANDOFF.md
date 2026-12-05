# Further Analysis Handoff

The report covers Introduction, Data Understanding and Preparation, and EDA. It uses three exclusive geographical groups: **Malaysia**, **Other Southeast Asia**, and **Rest of world excluding Southeast Asia**. The country membership and all numerical counts must come from the current code and regenerated exports.

## Choose the correct unit

- `data/processed/bleaching_samples.csv`: one cleaned survey event per `Sample_ID`.
- `data/processed/malaysia_samples.csv`: Malaysian events from that same dataset.
- `data/processed/bleaching_sites.csv`: one row per `Site_ID`, with full-sample and restricted summaries.
- `data/processed/site_group_comparisons.csv`: unique `(group_label, Site_ID)`.
- `data/processed/bleaching_site_associations.csv`: unique `(group_label, predictor, Site_ID)`.

Every export retains `exclusive_group`. Do not treat sample rows and site rows as interchangeable. Repeated events at one site can share conditions; one row per site avoids counting those events as separate sites but does not remove geographical or source dependence.

## Keep comparison membership explicit

The contextual **Rest of world (all non-Malaysian locations)** view combines both non-Malaysian geographical groups. The **Reef_Check 2003-2019 (non-Malaysian)** view is a source-period subset. These views overlap other groups, so never concatenate them and treat every long-table row as a different site. Conduct each intended comparison with its own membership definition.

Do not place these overlapping views together with the exclusive geographical groups in a single test.

The restricted window is **2003-2019**, derived from observed Malaysian Reef Check coverage. Apply it to events before site aggregation. The source-period sensitivity output records the corresponding Malaysian baseline; that baseline is not a fourth exclusive group. Shared calendar bounds do not ensure identical survey-year composition.

## Read the site fields correctly

`n_samples` and `Percent_Bleaching_mean` describe full-sample site summaries. `reef_check_window_n_samples` and `reef_check_window_bleaching_mean` describe the restricted subset. For each predictor, `full_` or `reef_check_window_` fields ending in `_mean`, `_paired_bleaching_mean` and `_n_complete` use the same complete sample pairs. Missing means are unavailable summaries, not zeros.

Descriptive association coefficients concern site averages, rather than within-site changes over time. A question about whether Malaysian associations differ from a comparator requires comparing the association estimates directly; separate within-group conclusions do not answer that question.

Before further inference, define the target population, comparison membership, sampling unit, dependence strategy and usable coverage. Review missingness, tied zeros, conflicting samples and source-period composition in `outputs/tables/`. Keep the original exclusions and weighting decisions visible. Use the source-period sensitivity view to assess comparability, and preserve all original raw records locally.

The ZIP omits the raw CSV. Restore your own copy to `data/raw/global_bleaching_environmental.csv` and follow `README.md` to reproduce the analysis. No numerical result should be copied from an earlier revision without checking the regenerated table.
