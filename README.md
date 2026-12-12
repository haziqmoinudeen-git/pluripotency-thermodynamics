# The thermodynamic cost of maintaining pluripotency

**Haziq Moinudeen** · [haziq.moinudeen.25@ucl.ac.uk](mailto:haziq.moinudeen.25@ucl.ac.uk)  
UCL Elizabeth Garrett Anderson Institute for Women’s Health, 84–86 Chenies Mews, London WC1E 6HU, United Kingdom.

![Transient records are written, reset and rewritten. A retained label persists across the same time window.](docs/media/banner.svg)

Why might a cell spend energy to keep several developmental futures open? This study relates the lifetime of molecular records to the power required to maintain developmental plasticity.

[MIT software](LICENSE) · [CC BY 4.0 data, figures and documentation](DATA_LICENSE) · [Third-party terms](THIRD_PARTY_NOTICES.md)

Paper pending · Supplement pending · Zenodo pending

## Check the published calculations

From a clean checkout on Linux with Python 3.12.7 and GNU Make, use the included derived data.

```bash
make environment
source .venv/bin/activate
make verify
```

This offline check validates 95 source views and writes the principal ratios to `results/principal.tsv`. Original protein cohort summaries are included. Individual protein coordinates and the complete respiration table require local restoration. See [input instructions](data/README.md) before running `make reproduce-publication` for all 11 plates, 76 panels and 12 supplementary table groups.

## What does it cost to reset a record?

Two cells can store the same amount of developmental information while replacing their molecular records at very different rates. In the model, a write event establishes a label. A reset removes it. A label that survives the commitment window can contribute to a persistent configuration.

$$
\frac{P_{\min}}{M}=\frac{k_{\mathrm B}T\ln 2}{t_c}\left[\log_2 K-I_{\mathrm{spec}}\right]\ln\!\left(\frac{1}{s}\right)
$$

Here **M** counts occupied records and **s** is survival over the commitment time **t**<sub>c</sub>. The ideal reset maps **K** possible labels to a common state. The discarded uncertainty is log₂ K − I<sub>spec</sub> bits under the model’s prior, with retained side information accounted for separately. Shorter persistence requires faster renewal. The biochemical model prices each replacement at ε, giving P<sub>bio</sub> / M = (ε / t<sub>c</sub>) ln(1/s). Neither expression measures whole-cell ATP consumption.

## From single cells to energy demand

The single-cell map follows 758 profiles during endoderm induction. Sampling time is encoded by colour and shape. The coordinates describe expression similarity. They do not track individual cells through time.

<p align="center"><a href="source_data/"><img width="68%" src="docs/media/2A.png" alt="UMAP of 758 single cells during endoderm induction, grouped by sampling time"></a></p>

<p align="center"><a href="source_data/"><img width="49%" src="docs/media/1C.png" alt="Survival probability over one, four and eight hours as the reset rate increases"></a><a href="source_data/"><img width="49%" src="docs/media/4E.png" alt="Inhibitor-sensitive oxygen consumption in embryonic stem cells and neural stem cells"></a></p>

<p align="center"><a href="source_data/"><img width="49%" src="docs/media/2D.png" alt="Apparent RNA half-life distributions for four human cell states"></a><a href="source_data/"><img width="49%" src="docs/media/3C.png" alt="Apparent RNA half-lives in wild-type and Smg5 or Smg6 knockout cells"></a></p>

The survival curves show the theoretical time windows. The respiration panel compares inhibitor-sensitive oxygen consumption. The RNA panels show individual apparent half-lives across human cell states and in a mouse surveillance perturbation. Protein labelling provides a separate comparison of replacement scenarios, including growth dilution. The reconstructed ATP supply comparison uses published fluxes and oxidative fractions.

[Figure sources](source_data/) · [Column definitions](data/columns.tsv) · [Methods](documentation/METHODS.md) · [AI assistance](documentation/AI_ASSISTANCE.md)

## Rebuild from study inputs

Use a separate checkout. Restore the local-only tables first. Follow [acquisition instructions](data/README.md) and the [dataset manifest](data/dataset_manifest.tsv) for GSE75748, GSE269272, GSE153455, GSE13609, GSE252199 and the published workbooks. Supply manual inputs first. After activating the environment, run

```bash
python3 production/acquire.py --fetch
make data
make all
```

Only designated downloads are fetched. Checksums protect against changed snapshots. In the original production run the processed-input stages were tested with local files and extracted tables. Live acquisition and workbook extraction remain untested. The independent cell-type snapshot and some supplementary results rely on archived outputs. The exact historical OmniPath graph may be unavailable. See [reproduction limits](documentation/REPRODUCIBILITY.md).

## Repository guide

```text
data/               Resource manifest and column definitions
source_data/        Derived tables used by the quick workflow
scripts/            Research analyses and embedding functions
handover_complete/  Recovery of supporting arrays and null draws
production/         Figure and table code, acquisition and tests
documentation/      Methods, validation and provenance
docs/               Static companion page and approved panel previews
```

[Environment](environment.yml) · [Locked dependencies](requirements.lock) · [Workflow](documentation/WORKFLOW.md) · [Data rights](DATA_LICENSES.tsv) · [Release notes](CHANGELOG.md)

## Citation

Haziq Moinudeen. *The thermodynamic cost of maintaining pluripotency*. Computational companion, v1.0.0. Cite the [original studies](data/dataset_manifest.tsv) alongside the [software](CITATION.cff).

```bibtex
@misc{moinudeen_pluripotency,
  author = {Moinudeen, Haziq},
  title = {The thermodynamic cost of maintaining pluripotency},
  howpublished = {Computational companion},
  version = {v1.0.0}
}
```
