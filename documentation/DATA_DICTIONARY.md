# Data dictionary

The [column definitions](../data/columns.tsv) give each field’s type, units, source study and method. Paths beginning with `processed/` correspond to `source_data/` in this repository. The [file inventory](../data/source_views.tsv) lists distributed tables. Three [local inputs](../data/local_inputs.tsv) are generated separately.

## Units and conventions

| Quantity | Interpretation |
|---|---|
| Time | Hours, except for published Huth half-lives in minutes. The analysis converts kinetic rates reported per minute to hourly rates. |
| RNA abundance | TPM denotes transcripts per million. The maintenance-cost index divides modelled replacement expenditure by the baseline TPM represented in the fitted pool. |
| Information | Label entropy, specificity, memory and Kullback–Leibler divergence are in bits. |
| Model grids | Suppression is one minus survival probability. Normalised cost is dimensionless. Fluxes are hourly. Numeric suffixes identify commitment windows in hours. |
| Relative decline | Rates and differences between gene classes are per hour. |
| Respiration and ATP | Birket oxygen consumption and reconstructed ATP supply are in pmol O₂ and pmol ATP, respectively, per minute per 10 µg protein. Varum estimates retain separate cell- and protein-based scenarios because the source panel omits the denominator. |
| Replacement scenarios | ATP equivalents per cell per hour. |

## Statistical fields

- `mean`, `median`, `q25`, `q75` and `sd` use the units of the measured quantity. Field and row labels take precedence over general units.
- Ratios, z scores, R² and probabilities are dimensionless. Blank fields and `NA` indicate missing values.
- `log_self` and `log_exit` are natural logarithms of hourly apparent protein incorporation rates. `selected` requires R² ≥ 0.7 for both fits. `delta` is the exit rate minus the self-renewal rate.
- In `anchored_ecdf`, `paired = 1` identifies within-entry differences. `frequency` gives the number of observations at each value.
