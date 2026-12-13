# Computational workflow

The studies were selected for their coverage of differentiation, molecular persistence, RNA surveillance and respiration. Selection was exploratory. The [study designs](../config/S1_design.tsv) describe the biological comparisons and the [input manifest](../data/dataset_manifest.tsv) identifies the source files.

| Command | Inputs and outputs |
|---|---|
| `make verify` | Checks the distributed tables and writes the principal numerical results to `results/principal.tsv`. |
| `make external` | Checks three locally restored tables against their reference hashes. |
| `make figures` | Renders four main figures, seven supplementary figures and 76 individual panels under `figures/`. |
| `make tables` | Writes machine-readable tables and LaTeX files under `tables/`. |
| `make reproduce-publication` | Runs the checks and generates the figures and tables from the distributed and restored data. |
| `make data` | Validates processed study inputs against the manifest. |
| `make analysis` | Runs the numbered analysis scripts, cross-study calculations and sensitivity analyses. |
| `make all` | Rebuilds the analyses, refreshes derived tables and regenerates the publication outputs. |

[Input preparation](../data/README.md) differs between figure reproduction and full analysis. Use a separate checkout for `make all` because it updates files in `source_data/`.

The [Makefile](../Makefile) specifies execution order. The [analysis scripts](../scripts/) compute study-level results. [Cross-study summaries](../handover_complete/recover.py) include matched cohorts, null distributions and sensitivity calculations. The [figure and table scripts](../production/) read the resulting tables.
