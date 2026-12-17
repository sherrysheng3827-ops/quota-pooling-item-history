# Source analyses and aggregate replay

**Quota Pooling and the Value of Item History in Customer Screening**

This folder contains the archived estimation programs, local study plans and aggregate inputs behind the paper. The separate paper-level scripts use these inputs to reconstruct the reported tables and figures. The replay here checks the underlying analyses, including diagnostic results beyond the published subset.

## Run from this folder

Use a fresh Python environment. The release was checked with CPython 3.12, NumPy 2.3.5 and pandas 3.0.1. Installation may require network access. Once the dependencies are installed, the commands below run offline.

```text
python -m pip install -r requirements.txt
python -B run_aggregate.py --check-only
python -B run_aggregate.py --output ../aggregate-results
```

The first check uses only the Python standard library and verifies the release manifests and 38 entries across four local design locks. The full replay includes these checks. It runs 15 analysis entry points, compares 28 regenerated CSV files with their archived counterparts and exits on a failed check. The comparison uses absolute tolerance 1e-8 and relative tolerance 1e-9 for numbers, with exact text and column order. Run without `-O` or `-OO` so the research scripts retain their assertions.

Keep `quota.zip` and `composition.zip` in this folder. The driver uses a temporary working directory, maintaining both compressed input archives and separate extracted copies. The source files stay unchanged. Select a new directory for `--output`. Omit this argument to perform the checks without retaining temporary results. Use `--check-only` if only the integrity check is needed.

The release preserves the source programs' relative paths. Original comments, project codes and file labels can refer to earlier drafts. The following crosswalk uses the submitted manuscript numbering.

## Reading the files

All gain measures count additional purchasing visits identified per 10,000 eligible visits. The denominator includes visits passed over by the policy. H measures the change in the gain from item history between pooling and short expiry. Δ equals H at the lower share less H at the higher share. Perform arithmetic on unrounded values before displaying three decimal places.

| Paper location | Files and computation |
|---|---|
| Table 1, Figure 3a/b, Figure S1 | `quota.zip` → `review/all_weeks.csv` at rate 10. Use full-week columns. Compute the original-source mean across E, C, R and M with equal source weights. Keep Y separate. |
| Figure 3c/d, S3, S6, S7, S18 | `quota.zip` → `review/by_source.csv`, `review/bootstrap.csv`, `review/cluster.csv`, `tables/intervals.csv`, `review/switch.csv`. The common interior drops 399 eligible visits at each end of a week following replay. Full weeks do not drop either end. |
| Table 2, Figure 4, S16–S17 | `weekly_audit.csv`, `audit_summary.csv`, `grid.csv`, `cluster_check.csv` and `score_check.csv`. For the primary contrast, use `composition.zip` → `results/intervals.csv`, metric D, block 4, lowerFamily and upperFamily. |
| S1–S4, S8–S9 | `quota.zip` → `inputs/`, `tables/`, `holdout/`, `id_audit.json`. These cover the chronological checks, monthly comparisons, A/B calendar pairing, forecast evaluation and alternative uncertainty calculations. |
| S5, S10 and S14 | `quota.zip` → `review/theory.csv` and `sign_bounds.csv`, then `tier.py` and `tier.csv` here. These verify specific examples underlying the theoretical results in Figure 2. |
| S11–S13 | `composition.zip` → `results/new.csv`, `new_slots.csv`, `earlier.csv`, `earlier_nested.csv`, `intervals.csv` and `groups.csv` in that same directory. `comparison.py` checks the fitted nested-score bound in equation (3) and the observed direction separately. |
| S15 | `state_week.csv` → `state_summary.py` → `state_means.csv` and `state_intervals.csv`. Subtract short expiry from pooling. Use block 4 for the four-week estimates. |
| S19, Figure S2 | `horizon/replay.csv` holds 1,200 aggregate rows. `horizon/sensitivity.csv` summarizes 30 rate-by-length combinations. The 200-visit horizon provides the reference cases. These files are distinct from the earlier `inputs/replay.csv` inside `quota.zip`. |

## Design and interval choices

- E, C, R and M identify electronics, cosmetics, Retailrocket and the main multi-category sample. Y is YOOCHOOSE. The letter C in a policy column indicates carryover. A in a score column denotes the augmented score. The A/B and D/F cohorts use additional customers from the **same** multi-category store and calendar period.
- A/B results use 20 paired calendar weeks. The main four-week circular bootstrap uses 20,000 draws with seed 12142030. Figure 3d reports individual intervals for the carryover contribution. The customer and item cluster intervals condition on the fitted policies.
- For D/F, average within each of 20 paired weeks before resampling. The 5% versus 15% comparison uses simultaneous 95% intervals across H at 5%, H at 15%, their difference and the chronological shortfall slope. The four-endpoint Bonferroni procedure uses quantiles 0.00625 and 0.99375. The block length is four weeks and the number of draws is 30,000. In Figure 4c only the first row uses the simultaneous limits. The remaining rows and the bands in Figure 4a/b use pointwise intervals. A sensitivity table may show different pointwise limits for the same mean.
- In `audit_summary.csv`, select basis `joint` and block 4. Group DF pairs the multi-category cohorts, while C comprises 11 cosmetics weeks. The low/high and left/right pairs refer to 5%/15% and 7.5%/8.5%. A1 and A2 are H. AD is their difference. outsideD is the hybrid contrast. The change in scoring preserves the original membership criterion and recalculates thresholds.
- The three estimates 3.174, 3.201 and 2.633 refer to full-week H, interior H, and the interior carryover contribution respectively. For the electronics example the difference of the unrounded early-release increments is approximately −0.0653964, which rounds to −0.065.

## Scope and access

The public replay begins with the aggregate observations and recorded diagnostics. Earlier participation lists, event archives, visit-level scores, selection records and customer and item identifiers are excluded. The authors' code for fitting, calibration, sampling and eligibility remains available for inspection. A fresh fit from the public event logs alone cannot exactly reconstruct the historical cohort exclusions.

- The A/B plan is in `quota.zip` → `holdout/raw/protocol.md`. Its English translation is adjacent to the original. `mechanism_plan.md` and `review_plan.md` record later analyses. In `composition.zip`, `initial/`, `plan.md` and `sample.txt` document the original ranges and the D/F amendment. These are local records. The hashes check archived content and cannot independently establish when an analysis was specified.
- State and cluster reconstruction require the original protected score panels. The files `state_check.py`, `audit_panels.py`, `cluster_check.py` and `horizon/replay.py` contain the relevant procedures. The last program also requires Numba and writes `horizon/inputs/replay.csv` when supplied with its score-cache directory. The frozen aggregate copy for distribution is `horizon/replay.csv`.
- Archived source data references appear in the paper, references 17–21. Consult the providers for access terms and the versions described in S1. The following links point to the original data records. This archive grants no rights to redistribute third-party logs.

| Provider | Data record |
|---|---|
| REES46 electronics | https://www.kaggle.com/datasets/mkechinov/ecommerce-events-history-in-electronics-store |
| REES46 cosmetics | https://www.kaggle.com/datasets/mkechinov/ecommerce-events-history-in-cosmetics-shop |
| REES46 multi-category | https://www.kaggle.com/datasets/mkechinov/ecommerce-behavior-data-from-multi-category-store |
| Retailrocket | https://www.kaggle.com/datasets/retailrocket/ecommerce-dataset |
| YOOCHOOSE | https://doi.org/10.5281/zenodo.7412233 |

See `PROVENANCE.md` for the preparation of the research files and the retained version evidence.

