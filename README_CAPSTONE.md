# DTSC 691 — Capstone: Conflict Onset (Stephanie Black)

## Contents
- Power BI datasets: `master_panel_for_bi_simple.csv`, `master_panel_for_bi_with_region.csv`
- Figures (in `Figures/`): `trend_onset_rate.png`, `roc_logit.png`, `pred_onset_vs_wgi.png`
- Appendices: `regional_summary.csv`, codebooks, `RUN_SUMMARY.txt`, `SESSION_INFO.txt`, model tables (`logit_*`)

## Notes
- Logistic regression with year fixed effects; AUC reported.
- Regions: World Bank with UN fallback; Kosovo assigned to Europe & Central Asia.
- Datasets are ordered by iso3, year for easy joins and visuals.
