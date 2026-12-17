# Quota Pooling and the Value of Item History in Customer Screening

Shirui Sheng (corresponding author), Xin Zhou, Shuyao Li and Wenyue Guan

This repository contains the analysis programs and aggregate data for the paper. It separates the gain from changing the timing of customer contacts from the gain from adding item history to a screening score. The outcome is the number of purchasing visits selected per 10,000 eligible visits. The replay does not estimate sales caused by contacting a customer.

## Inspect the results

- [Table 1](replication/reference/Table_1.csv) compares the gains from item history across five retail datasets. [Table 2](replication/reference/Table_2.csv) compares customer compositions at two stores.
- [The output index](replication/index.csv) maps two main tables, four main figures, 28 supplementary tables and two supplementary figures to their generated files.
- [The data guide](DATA.md) describes the inputs, units, aggregation levels and limits of reproduction.
- For the interactive version of Figure 2, download the repository and open `replication/Figure_2_Interactive.html` in a local browser. The figure runs offline.

## Reproduce the analysis

Download and extract the repository to a short path. Keep the two archives in `replication/source/` compressed. Run the commands from the repository root using Python 3.12 in a clean virtual environment. The first check uses only the standard library.

```sh
cd replication
python -B reproduce.py --check-only
python -m pip install -r requirements.txt
python -B reproduce.py --full
```

On Windows, if the system code page does not support Unicode, run `$env:PYTHONUTF8 = "1"` first in PowerShell. The scripts read local files. Only package installation may require a network connection. For a second run, give a new output location with `python -B reproduce.py --full --out results_2`.

The full run creates `replication/results/`. Start with `quota/Table_1_Figure_3ab.csv` and `composition/Table_2.csv` under that folder. Keep the original CSV files unchanged. Excel can alter encoding or numeric precision when saving. The integrity check is sensitive to line endings.

## What the checks establish

The [replication directory](replication/) contains the files of Data S1, including their original integrity manifests. The calculations start from aggregate inputs. The article checks cover the two main tables, 28 supplementary tables and selected confidence intervals. The full run also verifies the study records, repeats 15 underlying analyses and compares 28 regenerated CSVs with archived results.

A Windows x64 verification used CPython 3.12.14, NumPy 2.3.5, pandas 3.0.1 and ReportLab 4.4.9. The package retains the original ReportLab 4.4.10 pin in the [requirements file](replication/requirements.txt). All 28 regenerated CSVs matched numerically in this verification. Fonts can affect the appearance of regenerated figures.

For further details, see [reproduction instructions](replication/README.md), [the aggregate replay](replication/source/README.md) and [provenance](replication/source/PROVENANCE.md).

## Access and citation

The release omits raw event logs, customer identifiers, visit-level scores and historical exclusion records. It cannot refit the original visit-level models or reconstruct every cohort. The [data sources](DATA.md#original-event-logs) have their own access conditions. This repository does not grant rights to those datasets.

Author order and software citation metadata are in [CITATION.cff](CITATION.cff). Cite the original dataset providers when using their data.
