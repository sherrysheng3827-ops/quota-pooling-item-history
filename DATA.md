# Aggregate data and output guide

## Units and notation

The policy selects visits before the purchase window ends. One hit is a selected visit with a purchase during the outcome window. Gain estimates use 10,000 eligible visits as the denominator. Shares, counts, percentage points and monetary illustrations are labelled separately.

| Symbol | Meaning |
|---|---|
| O, A | Behavioral score and score augmented with item history. |
| S, C, P | Short expiry, carryover and pooling of contact slots. |
| G | Difference in hits between A and O under the same quota rule. |
| H | G(P) minus G(S). The carryover term is G(C) minus G(S). The early-release term is G(P) minus G(C). |
| Δ | H at the lower share minus H at the higher share. Some scripts use D for this contrast. |

The four-source average gives the same weight to each source after averaging across its full weeks. YOOCHOOSE is reported separately. The full-week comparison and the common interior of each week have different denominators. Compute contrasts before rounding.

## Files in the source folder

The two ZIP files hold the historical quota and composition analyses, including their inputs, programs and dated records. Keep both archives intact. The driver reads the nested manifests. The table below counts data rows in the CSV files stored directly in the source folder or its horizon subfolders.

| File | Rows | Contents |
|---|---:|---|
| [audit_summary.csv](replication/source/audit_summary.csv) | 720 | Resampling summaries for contrasts across customer compositions |
| [cluster_check.csv](replication/source/cluster_check.csv) | 10 | Aggregate uncertainty and concentration by contrast |
| [comparison.csv](replication/source/comparison.csv) | 40 | Weekly bounds and observed contrasts by cohort |
| [grid.csv](replication/source/grid.csv) | 34 | Complementarity over the composition grid |
| [score_check.csv](replication/source/score_check.csv) | 51 | Weekly comparisons of top-ranked groups |
| [state_intervals.csv](replication/source/state_intervals.csv) | 627 | Interval estimates by series, block size and measure |
| [state_means.csv](replication/source/state_means.csv) | 44 | Average changes by share and scoring rule |
| [state_week.csv](replication/source/state_week.csv) | 676 | Weekly changes by share and scoring rule |
| [tier.csv](replication/source/tier.csv) | 4 | Numerical examples for the top group |
| [weekly_audit.csv](replication/source/weekly_audit.csv) | 969 | Weekly checks for scoring rules and customer composition |
| [horizon/inputs/records.csv](replication/source/horizon/inputs/records.csv) | 120 | Aggregated counts by series, week and quota rate |
| [horizon/replay.csv](replication/source/horizon/replay.csv) | 1,200 | Weekly policy comparisons by rate and horizon |
| [horizon/sensitivity.csv](replication/source/horizon/sensitivity.csv) | 30 | Effect estimates and intervals by rate and horizon |

## Reference displays and calculations

The [30 display tables](replication/reference/) preserve the rounded numbers in the manuscript and appendix. They are used for checks. The calculations use the aggregate inputs. Links in the [output index](replication/index.csv) are paths relative to the result folder created by the driver. Some cluster and resampling checks start from archived summaries. The historical programs may require earlier records that are unavailable here.

## Original event logs

The first three data sources were supplied by the REES46 Marketing Platform. Consult each provider for access and reuse conditions. The Zenodo link identifies an input dataset, not a DOI for this software.

- [REES46 electronics](https://www.kaggle.com/datasets/mkechinov/ecommerce-events-history-in-electronics-store)
- [REES46 cosmetics](https://www.kaggle.com/datasets/mkechinov/ecommerce-events-history-in-cosmetics-shop)
- [REES46 multi-category](https://www.kaggle.com/datasets/mkechinov/ecommerce-behavior-data-from-multi-category-store)
- [Retailrocket](https://www.kaggle.com/datasets/retailrocket/ecommerce-dataset)
- [YOOCHOOSE, Zenodo record 7412233](https://doi.org/10.5281/zenodo.7412233)
