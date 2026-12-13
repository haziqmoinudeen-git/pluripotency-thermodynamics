# Computational methods

## Developmental information

The [landscape analysis](../scripts/01_landscape.py) estimates the relative activity of five [developmental programmes](../configs/programmes.json) during endoderm induction. Kullback–Leibler divergence quantifies displacement from the initial programme distribution. The single-cell and bulk references are 0 and 12 hours, respectively. The network analysis estimates signalling entropy from expression-weighted transitions on the human interaction graph.

The [single-cell embedding](../scripts/06_figures.py) uses 30 principal components and UMAP with 20 neighbours and a minimum distance of 0.3. Both steps use a random seed of zero.

## RNA kinetics and surveillance

The [transcriptional arrest analysis](../scripts/02_turnover.py) fits log₂(TPM + 0.05) at 0, 1 and 8 hours. Eligible fits have a negative slope and R² ≥ 0.5. A separate analysis compares relative decline across a shared gene set. Expression-matched samples provide the reference distribution for regulatory gene classes.

The [mouse surveillance analysis](../scripts/03_nmd.py) estimates apparent half-lives from pulse–chase measurements. The [retention analysis](../scripts/final_analysis.py) corrects for untreated background. The two estimators use different eligibility criteria. Sample sizes refer to the indicated assay and filtering step.

## Molecular renewal and energetic expenditure

The [stochastic model](../scripts/05_model.py) relates write and reset rates to stationary occupancy, uninterrupted persistence and resetting flux. The ideal logical cost depends on the label uncertainty discarded during resetting. The [biochemical calculations](../scripts/04_energetics.py) use synthesis and removal costs per nucleotide, transcript lengths and an assumed cellular RNA pool.

[Protein replacement scenarios and ATP reconstruction](../scripts/final_analysis.py) account for growth dilution in the protein labelling data and estimate ATP supply from published oxygen fluxes and oxidative fractions. The [study designs](../config/S1_design.tsv) specify the units of observation and experimental conditions for each comparison.
