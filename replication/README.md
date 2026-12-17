# Quota Pooling and the Value of Item History in Customer Screening

**Data S1 • Online supporting information**  
Shirui Sheng (corresponding author), Xin Zhou, Shuyao Li and Wenyue Guan

## Getting started

Extract the outer ZIP to a short local path. Keep the ZIP files in `source` compressed. To explore Figure 2 without installing Python, open `Figure_2_Interactive.html` locally in a browser with JavaScript enabled. It works offline.

To reproduce the analysis, open a terminal in the folder containing this README. We tested CPython 3.12 and the versions in `requirements.txt`. Installing packages may require network access. The analyses use local files only.

```text
python -m pip install -r requirements.txt
python -B reproduce.py --full
```

Use `python -B reproduce.py --check-only` to verify the file checksums and study-plan locks alone. Use `python -B reproduce.py` to run just the paper-level calculations and integrity checks. The full run adds two independent verification programs and executes the 15 underlying aggregate analysis programs and compares 28 regenerated CSV files with the source results. Do not enable Python optimization. Each run writes to a new folder. If `results` already exists, give the next run a fresh name, for example `--out results_2`.

## Reading the results

Start with `index.csv`. It maps each main and supporting table or figure to one or more files inside the output folder. A vertical bar separates multiple paths. The 30 CSV files in `reference` preserve the submitted table displays, including rounding, minus signs and confidence intervals. The model and estimators never read these tables. The checks compare displayed gains, contrasts and week counts for the main tables and all seven intervals in Figures 3d and 4c. The script `check_supplement.py` then checks the numerical entries in all 139 supporting table rows and two additional intervals in Sections S4 and S12. The scripts stop on failed checks.

| Files | Contents |
|---|---|
| `Figure_1.csv` | Availability of each slot by ten-visit block. The 20, 210 and 400 available cells describe use windows. All policies allocate 20 slots. |
| `model/` | Figure 2 grid, zero crossings, offline interactive plot and numerical examples for S5, S10 and S14. The model is deterministic. |
| `quota/` | Table 1, Figure 3, full weeks, common interiors, monthly estimates, forecasts, cluster checks and timing comparisons. |
| `composition/` | Table 2, Figure 4, composition, hybrid scores, week-level contributions and horizon sensitivities. |
| `figures/` | Vector versions of Figures S1 and S2. The four main figures use the regenerated results and weekly aggregates in source. No input images are required. |
| `aggregate/` | Underlying analysis results from the full run. See `source/README.md` and `source/PROVENANCE.md` for the original file structure, recorded plans and data history. |

## Definitions and intervals

A hit is an eligible visit with a subsequent purchase in the defined window that the policy selects. Report gains per 10,000 **eligible visits**, including those the policy passes over. Counts, percentages, probabilities and monetary examples have their own units. G is the gain from adding item history under a given policy. H = G(P) − G(S). The two components are G(C) − G(S) for carryover and G(P) − G(C) for early release. Δ is H at the lower share less H at the higher share. Compute all differences before rounding. Some script columns use D for Δ.

- Table 1 and Figures 3a–b use full weeks. Average weeks within each source and weight the four original sources equally. Figure S1 plots their 53 weeks. Table 1 lists the 16 YOOCHOOSE weeks separately.
- Figures 3c–d use a common interior after removing 399 visits at each end of each replayed week. Figure 3d gives three individual 95% intervals for the same carryover contrast. Paired weeks, customers and last items are distinct resampling or clustering units.
- Figure 4a–b uses pointwise 95% intervals. The starred 5% versus 15% result for D and F in Figure 4c has a simultaneous 95% interval of [3.141, 5.668]. See Tables S19 and S24. The other three contrasts in that panel use pointwise 95% intervals. The pointwise weekly interval [3.406, 5.403] for the same primary estimate in Table S25 is a sensitivity check.
- Table S28 gives pointwise 95% intervals at three selected horizons. Figure S2 uses all 30 rate-by-horizon combinations. The file for each comparison retains extra decimal places for checking the displayed values.

## Scope of reproduction

The distribution starts from aggregate inputs. It includes the research programs, local study plans and the weekly summaries needed for the reported comparisons. The theoretical examples can be recomputed directly. Some sensitivity estimates use archived aggregate cluster or bootstrap summaries. The supplied scripts do not refit visit-level scores or reconstruct every exclusion from event histories. No raw event logs, visit-level score panels or prior-participation lists are included. Exact cohort construction requires the historical exclusion records. Consult main references 17–21 or supplementary references 1–5 for the event data and the providers’ access conditions.


## Figures and independent checks

The default run produces all six vector PDFs, along with the offline interactive Figure 2. To make the 800 dpi RGB TIFFs, install Pillow and pypdfium2 with python -m pip install Pillow pypdfium2. Then run the following command using the output folder from the preceding step. The TIFFs use Arial, Pillow 13.0.0 and pypdfium2 5.13.0. Font substitution or a different PDF renderer may affect rasterization.

    python -B article_figures.py --input results --out results/figures --tiff

The source of each mark can be checked as follows.

- Figure 1 maps the 1,200 entries in Figure_1.csv. Figure 2 uses the deterministic grid in model/model.csv and the boundaries in model/roots.csv. The offline HTML explorer retains its own layout.
- Figure 3b plots the full-week H estimates in quota/Figure_S1_and_forecasts.csv for the four original sources and YOOCHOOSE. The horizontal coordinate is exact. Vertical spacing separates overlapping symbols. Diamonds show source means or the equally weighted mean of the four original sources. No weekly observations are pooled for that summary row.
- Figure 3c pairs cohorts A and B by date at rate 10 in review/all_weeks.csv inside source/quota.zip. Each fine trace links the two-cohort averages of GS, GC and GP for one of the 20 dates. These columns refer to the common interior. The mean trace and both increments use quota/Figure_3c.csv. The code checks the means before plotting.
- Figure 4 uses the scenario estimates in composition/Figure_4ab.csv and the contrasts in composition/Figure_4c.csv. Short vertical ticks locate observed weekly shares in source/weekly_audit.csv. Filtering on joint and low selects one record per cohort and week. The observed column supplies the share, independently of the scenario column p. The two rows in panel a identify cohorts D and F.
- Figure S1 orders full weeks separately by source. Figure S2 shows all 30 scenarios with the archived pointwise 95% intervals for both contrasts. See composition/Figure_S1.csv and composition/Figure_S2.csv.

The two optional checks below also run as part of --full. The first uses integer arithmetic for the theoretical examples. The second verifies key estimates and intervals with separate implementations applied to the archived aggregates.

    python -B independent_theory.py
    python -B independent_stats.py

## Historical files and access

Use reproduce.py as the entry point. Files under source, including nested earlier/ directories, document successive stages of the study. Historical programs can refer to earlier data releases, local paths, dependencies and participant exclusion files that are not distributed. In particular, the earlier external.py and the Zenodo-specific external_zenodo.py refer to different releases. The YOOCHOOSE results here use Zenodo 7412233. Historical visit-level programs are retained for inspection and are not a stand-alone pipeline for refitting from public logs.

The first three datasets are provided by the REES46 Marketing Platform (https://rees46.com/). The following are source links only. Observe the terms of each provider.

- https://www.kaggle.com/datasets/mkechinov/ecommerce-events-history-in-electronics-store
- https://www.kaggle.com/datasets/mkechinov/ecommerce-events-history-in-cosmetics-shop
- https://www.kaggle.com/datasets/mkechinov/ecommerce-behavior-data-from-multi-category-store
- https://www.kaggle.com/datasets/retailrocket/ecommerce-dataset
- https://doi.org/10.5281/zenodo.7412233
