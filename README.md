# Coral Bleaching: Malaysia in a Global Context

KIE4033 Assignment 1, SDG 14: Life Below Water. This repository contains the reproducible Python code, notebook, data and descriptive outputs supporting the Introduction, Data Understanding and Preparation, and Exploratory Data Analysis sections. Further analysis guidance is documented separately in `HANDOFF.md`.

Repository: https://github.com/jimmyjamyu/KIE4033-Coral-Bleaching

The formatted six-page report sections are maintained separately in the group's Word document. The earlier local five-page PDF and its formatting script are excluded from this repository to avoid distributing an outdated layout.

## Start here

1. Download this repository using **Code > Download ZIP** and extract it, or clone it with Git. The original `global_bleaching_environmental.csv` is included in `data/raw/`; keep it unchanged.
2. Open a terminal in this project folder and run the commands below. Paths are relative to this folder.
3. Inspect `outputs/figures/`, `outputs/tables/` and the notebook, and use the processed CSVs for further analysis.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe analysis.py
```

`analysis.py` has numbered `# %%` sections explaining each step. Running it rebuilds the processed data, descriptive tables and figures from the original CSV. It does not alter the separately maintained Word report.

```powershell
.\.venv\Scripts\python.exe make_notebook.py
```

The notebook rebuild executes all eleven code cells and embeds five figures. Method evidence is retained in the code cells, printed cleaning/comparison outputs, complete-pair counts, and `outputs/verification.json`. Keep the code and resulting table or figure together when recording your own reproduction evidence. Replace group [XY] in the final submission and insert the repository URL above.

## What the comparisons mean

The main report uses three geographical groups. Each eligible site belongs to one `exclusive_group`:

| Exact value | Membership |
|---|---|
| `Malaysia` | Malaysian locations |
| `Other Southeast Asia` | The documented Southeast Asian countries other than Malaysia |
| `Rest of world excluding Southeast Asia` | Locations outside Southeast Asia |

Use the country membership implemented in `analysis.py`; do not infer region from an ocean label. The country checks and exclusions are retained in the audit outputs.

Two additional views are available in the comparison exports:

- **Rest of world (all non-Malaysian locations)** includes both other Southeast Asian locations and locations outside Southeast Asia.
- **Reef_Check 2003-2019 (non-Malaysian)** restricts non-Malaysian samples to one source and the observed Malaysian Reef Check calendar window.

These contextual views overlap the geographical groups. They must not be combined into a single table of independent observations. The source-period restriction aligns calendar bounds and source, rather than individually pairing sites. The Malaysian Reef Check baseline is documented in the source-period sensitivity output; it is not an additional exclusive group.

## Preparation and descriptive methods

The script reads `nd` as missing, checks identifiers, numeric values, dates and plausible ranges, and preserves valid zero bleaching. Repeated rows with the same `Sample_ID` are checked before identical bleaching repetitions are collapsed. Samples with conflicting bleaching values are flagged and excluded from the primary descriptive analysis. Missing outcomes are not filled with invented values.

Cleaned samples and site summaries serve different purposes. A sample is a survey event; one site can have several events. Site summaries average retained samples within a site, giving each site one record in a geographical comparison. Restrict samples to the required source and period before calculating a restricted site mean. Counts and field meanings are saved with the outputs so these units remain visible.

Stacked bars describe the four bleaching bands, and ECDFs show the fraction at or below each bleaching percentage. Hexagonal bins show sample counts in dense relationship plots, with logarithmic colour where labelled. Descriptive Spearman coefficients summarise rank association and are read alongside the plots. Equal values receive average ranks. Outcome-predictor summaries use the same complete sample pairs within each site. No inferential conclusions follow from these descriptive coefficients.

`SSTA_DHW` adds qualifying weekly sea-surface temperature anomalies during the previous 12 weeks. `Turbidity` is the Kd490 light-attenuation proxy, rather than a direct pollutant concentration. Historical survey coverage, repeated sites and source composition affect interpretation.

## Shared data files

All five processed exports include `exclusive_group`.

| File in `data/processed/` | Unit and purpose |
|---|---|
| `bleaching_samples.csv` | One retained `Sample_ID`; global sample-level descriptions |
| `malaysia_samples.csv` | The Malaysian subset of the same cleaned samples |
| `bleaching_sites.csv` | One `Site_ID`; canonical site summaries |
| `site_group_comparisons.csv` | One `(group_label, Site_ID)`; exclusive and contextual comparison views |
| `bleaching_site_associations.csv` | One `(group_label, predictor, Site_ID)`; complete-pair site summaries |

In the canonical site table:

- `n_samples` and `Percent_Bleaching_mean` describe the retained full-sample site summary.
- `comparison_groups` records contextual memberships; it does not replace `exclusive_group`.
- `reef_check_window_n_samples` and `reef_check_window_bleaching_mean` describe the source-period subset.
- `full_<predictor>_mean`, `full_<predictor>_paired_bleaching_mean` and `full_<predictor>_n_complete` use matched complete sample pairs for that predictor. The `reef_check_window_` versions apply the same rule after the source-period restriction.

Missing restricted or paired means mean that no usable observations were available for that calculation. They are not zero bleaching. Data-quality flags and excluded records belong in `outputs/tables/`, alongside the cleaning and coverage audits. Use the regenerated files for numerical counts rather than copying counts from an older project revision.

## Sources and attribution

The original BCO-DMO dataset and derived data are shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [DATA_LICENSE.md](DATA_LICENSE.md) for the complete attribution, raw-file checksum and description of changes. This data notice does not assign a software licence to the code.

- van Woesik, R., & Burkepile, D. (2022). *Bleaching and environmental data for global coral reef sites from 1980-2020*. BCO-DMO, Version 2, 2022-10-14. [Dataset and metadata](https://www.bco-dmo.org/dataset/773466), [DOI](https://doi.org/10.26008/1912/bco-dmo.773466.2).
- van Woesik, R., & Kratochwill, C. (2022). *A global coral-bleaching database, 1980-2020*. Scientific Data, 9, 20. [Original paper](https://doi.org/10.1038/s41597-022-01121-y).
- NOAA. [What is coral bleaching?](https://oceanservice.noaa.gov/facts/coral_bleach.html).
- NOAA. [How do coral reefs benefit the economy?](https://oceanservice.noaa.gov/facts/coral_economy.html).
- Reef Check Malaysia (2021). [2020 annual survey report release, 19 April 2021](https://reefcheck.org.my/reef-check-malaysia-releases-2020-annual-survey-report-urges-stakeholders-to-play-their-part/).
- NOAA NCEI. [CoRTAD thermal-stress definitions](https://www.ncei.noaa.gov/products/coral-reef-temperature-anomaly-database).
- SciPy. [ECDF](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ecdf.html), [Spearman correlation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html), [average ranks for ties](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.rankdata.html).
- Matplotlib. [Hexagonal binning](https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.hexbin.html).

Record the eventual GitHub repository URL in the group submission. The report filename required by the assignment is `KIE4033_Asgn1_GroupXY.pdf`; replace `GroupXY` with the assigned group identifier when assembling the complete report.
