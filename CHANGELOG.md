# Changelog

## 2026-12-05 - GitHub analysis package

- Included the unchanged original CSV and all five cleaned sample/site exports for reproducibility.
- Added `DATA_LICENSE.md` with the original creators, Version 2 DOI, CC BY 4.0 link, checksum and description of processing changes.
- Included the cell-based analysis, executed notebook, figures, descriptive tables and verification record.
- Updated the README with the repository address and installation/reproduction instructions.
- Excluded the older five-page PDF, HTML and report-formatting script because the six-page report layout is maintained separately in the group's Word document.
- Preserved the analysis and grouping definitions; this packaging update adds no inferential analysis.

## 2026-12-02 - Exclusive geographical comparisons

- Defined the main geographical variable as `exclusive_group`, with exact values `Malaysia`, `Other Southeast Asia`, and `Rest of world excluding Southeast Asia`.
- Kept the overlapping all-non-Malaysian and restricted Reef Check comparison views in separate long exports. Their full labels distinguish their memberships from the exclusive geographical groups.
- Corrected the source-period comparison to the observed Malaysian Reef Check window, **2003-2019**. Restricted samples are selected before site means are calculated.
- Retained the Malaysian Reef Check baseline as source-period sensitivity information, rather than adding it as an exclusive geographical group.
- Standardised shared sample, site, group-comparison and predictor-association exports, preserving `exclusive_group` throughout.
- Documented the canonical full-sample and restricted site means, counts and predictor-specific complete-pair summaries.
- Located flagged records and data-quality audits under `outputs/tables/` to keep them separate from the analysis-ready processed data.
- Used full geographical and contextual group names in report tables and figure labels. Site counts and sample counts are labelled separately.
- Scoped the main report to five pages covering Introduction, Data Understanding and Preparation, and EDA. Project instructions and further-analysis notes are kept in these documentation files.
- Preserved the original CSV locally and omitted it from the distributable ZIP.
- Expanded the Introduction with verifiable NOAA and Reef Check Malaysia sources, defined SSTA_DHW over the previous 12 weeks, and retained all three research questions as normal questions.
- Removed internal project instructions from the report and retained them in README and HANDOFF; the report has no working-version header or footer labels.
- Restored side-by-side numerical summaries with n, mean, SD, median, quartiles and missing counts for five variables.
- Replaced the crowded boxplots with descriptive bleaching-band bars, added source/year coverage, and replaced the full-global matrix with separate Malaysia and pooled-rest-of-world heatmaps.
- Kept the Malaysian source-period baseline to one sentence in the report and added the requested descriptive pattern paragraph.

### Verification record

Numerical results are generated from the supplied CSV. Check restricted non-Malaysian coverage and the exclusive geographical counts against the current `outputs/tables/` and processed exports after running `analysis.py`. Earlier overlapping-group counts and earlier window definitions must not be reused. This changelog records the revised definitions; it does not substitute for execution and output verification.


### Recomputed counts and checks to retain

| Exclusive group | Samples | Sites | Repeat sites |
|---|---:|---:|---:|
| Malaysia | 2146 | 594 | 381 |
| Other Southeast Asia | 2553 | 1238 | 570 |
| Rest of world excluding Southeast Asia | 18564 | 9235 | 2467 |

The non-Malaysian Reef_Check 2003-2019 sensitivity view has 9079 samples at 3348 sites. All reported numbers were recomputed and independently reviewed; no numerical result remains unverified.

### Decisions to double-check

- Use exclusive_group for the three geographical groups; pooled and source-period views overlap and must remain separate.
- The corrected source window is 2003-2019, based on actual Malaysian Reef_Check coverage. Shared bounds do not pair individual years or sites.
- The pooled Rest of world summary and heatmap include Other Southeast Asia; the exclusive remainder does not.
- Choose the inferential sampling unit explicitly; sample rows and site means represent different units.
- Confirm the Southeast Asian country whitelist and complete [XY] and [repository URL].
