# Reproducing the results

The [locked environment](../requirements.lock) uses Python 3.12.7 on Linux. After [installation](../README.md#computational-reproducibility), `make verify` checks the distributed source files offline. Protein cohort counts come from aggregate summaries unless the individual measurements are available locally.

## Figures and tables

Follow the [input instructions](../data/README.md) to reconstruct the protein incorporation and fit-quality tables from Alamillo et al. and to transcribe the respiration table from Birket et al. Run `make reproduce-publication` to generate all figures and tables. Individual protein checks run when the paired data are present.

## Upstream analysis

The full [workflow](WORKFLOW.md) requires matching versions of the OmniPath graph, RefGene annotation, 2023 Gene Ontology library and Varum source image. The acquisition script verifies their SHA256 hashes. The original OmniPath query parameters are unavailable. Without the matching graph, the distributed network results remain available for figure reproduction.

The independent cell-type comparison uses the supplied [snapshot summary](../source_data/legacy/landscape_celltype_variants.csv). Its complete generation procedure is unavailable. The [refresh script](../production/refresh.py) replaces tables with matching analysis outputs and retains the distributed grids, matched observations and summary controls for which no replacement is generated.
