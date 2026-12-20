# The thermodynamic cost of maintaining pluripotency

**Haziq Moinudeen** · [haziq.moinudeen.25@ucl.ac.uk](mailto:haziq.moinudeen.25@ucl.ac.uk)  
Elizabeth Garrett Anderson Institute for Women’s Health, University College London, 84–86 Chenies Mews, London WC1E 6HU, United Kingdom.

![Molecular records across a commitment window. One label undergoes repeated writing and resetting while another persists.](docs/media/banner.svg)

Differentiation stabilises molecular information specifying a developmental identity. Pluripotency preserves the capacity to acquire several such identities. We propose that the continual resetting of incipient developmental configurations contributes to the elevated metabolic demand of pluripotent cells.

In the ideal logical-reset model, the minimum power per occupied record depends on the uncertainty among developmental labels and the rate of resetting.

$$
\frac{P_{\min}}{M}=\frac{k_{\mathrm B}T\ln 2}{t_c}\left[\log_2 K-I_{\mathrm{spec}}\right]\ln\left(\frac{1}{s}\right)
$$

Here *s* is the probability that a record persists throughout the commitment interval *t*<sub>c</sub>. For *K* possible labels and developmental specificity *I*<sub>spec</sub>, resetting a common register discards log₂ *K* − *I*<sub>spec</sub> bits.

<p align="center"><a href="source_data/recovered/legacy_umap.tsv"><img align="middle" width="54%" src="docs/media/2A.png" alt="UMAP of 758 human cells sampled over 96 hours of endoderm induction"></a> <a href="source_data/legacy/turnover_rates.csv.gz"><img align="middle" width="43%" src="docs/media/2D.png" alt="Apparent RNA half-life distributions in human pluripotent cells and three germ-layer derivatives"></a></p>

*Figure 2A, D.* Single-cell transcriptional states during endoderm induction and apparent RNA half-lives across four human cell states. Human pluripotent cells exhibited a 2.27-fold higher modelled RNA maintenance-cost index than endoderm.

## Computational reproducibility

Run these commands from the repository root on Linux with Python 3.12 and GNU Make.

```bash
make environment
source .venv/bin/activate
make verify
```

The verification step checks 95 source files and writes the principal ratios to `results/principal.tsv`. Follow the [input instructions](data/README.md) to restore three local tables, then run `make reproduce-publication` for the figures and tables. See the [analysis workflow](documentation/WORKFLOW.md) and [reproduction notes](documentation/REPRODUCIBILITY.md) for upstream inputs.

## Data and code availability

- [Source data](source_data/) · [Study accessions](data/dataset_manifest.tsv) · [Data dictionary](data/columns.tsv)
- [Analysis scripts](scripts/) · [Publication code](production/) · [Methods](documentation/METHODS.md)
- [Research website](https://haziqmoinudeen-git.github.io/pluripotency-thermodynamics/) · [AI-assisted research](documentation/AI_ASSISTANCE.md) · [Zenodo DOI 10.5281/zenodo.25148310 (published 13 December 2026)](https://doi.org/10.5281/zenodo.25148310)

## Citation and licensing

Haziq Moinudeen. *The thermodynamic cost of maintaining pluripotency*. [Computational companion v1.0.0](CITATION.cff).

```bibtex
@misc{moinudeen_pluripotency,
  author = {Moinudeen, Haziq},
  title = {The thermodynamic cost of maintaining pluripotency},
  howpublished = {Computational companion},
  version = {v1.0.0},
  doi = {10.5281/zenodo.25148310},
  url = {https://github.com/haziqmoinudeen-git/pluripotency-thermodynamics}
}
```

[MIT](LICENSE) covers the original code. [CC BY 4.0](DATA_LICENSE) covers original derived data, figures and documentation. [Third-party terms](THIRD_PARTY_NOTICES.md) apply to external materials.
