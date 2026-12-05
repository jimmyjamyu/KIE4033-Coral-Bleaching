# Dataset licence and attribution

The datasets in `data/raw/` and `data/processed/` are redistributed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/).

Source: van Woesik, R., & Burkepile, D. (2022). *Bleaching and environmental data for global coral reef sites from 1980–2020*. Biological and Chemical Oceanography Data Management Office (BCO-DMO), Version 2, dated 2022-10-14. [Dataset DOI](https://doi.org/10.26008/1912/bco-dmo.773466.2). [Official metadata](https://www.bco-dmo.org/dataset/773466), checked 5 December 2026.

`data/raw/global_bleaching_environmental.csv` is an unmodified copy. Its MD5 checksum is `42a6f10a6efa9e6b926d04b86b45a19f`; its SHA-256 checksum is `78cc014b1e7887f26f4c44a40d4d9213212f3c6217541c6a1b69e723b61bfacb`.

The processed files were derived for this assignment. Changes include interpreting `nd` as missing, collapsing identical repeated sample outcomes, excluding samples without usable outcomes or with conflicting outcomes, selecting variables, adding geographical groups, and calculating site averages and complete-pair environmental summaries. The cleaning code and audit outputs document these changes.

Please credit the original dataset creators, link to the source and licence, and identify further modifications when sharing these data. The original creators and BCO-DMO do not endorse this project.

Associated publication: van Woesik, R., & Kratochwill, C. (2022). *A global coral-bleaching database, 1980–2020*. Scientific Data, 9, 20. [Publication DOI](https://doi.org/10.1038/s41597-022-01121-y).

This notice concerns the datasets. It does not assign a software licence to the analysis code.
