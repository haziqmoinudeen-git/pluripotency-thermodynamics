# Numerical tests

Run `make verify` from the repository root. The [integrity checks](../production/validate_views.py) compare the distributed files with the [SHA256 inventory](../data/source_views.tsv).

The [numerical tests](../production/check.py) cover entropy, divergence, stationary occupancy, resetting flux, persistence, RNA decay, growth dilution, energy conversion and ATP reconstruction. The principal ratios are written to `results/principal.tsv`.

After [restoring the local inputs](../data/README.md), run `make reproduce-publication`. The final test checks for four main figures, seven supplementary figures and 76 panels in each of PDF, SVG and PNG, plus twelve supplementary LaTeX tables.
