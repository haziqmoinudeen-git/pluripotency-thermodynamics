# Study inputs

The [file inventory](source_views.tsv) lists the derived data used by `make verify`. Figure and table reproduction requires three additional tables. Obtain the source material under the [applicable terms](../THIRD_PARTY_NOTICES.md). Run the commands from the repository root with the Python environment active.

## Protein incorporation

Figures 3F and S4B–D and Table S9 use two workbooks from [Alamillo et al.](https://doi.org/10.1016/j.crmeth.2025.101104) (PMC12296481).

```bash
python3 production/fetch_protein.py
python3 production/restore.py --protein workbooks
```

For manual acquisition, save [mmc5.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12296481.1/mmc5.xlsx) and [mmc7.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12296481.1/mmc7.xlsx) in `workbooks/` and run the second command. For previously extracted measurements, use `python3 production/restore.py --extracted research/final_inputs/alamillo_proteins.tsv.gz`.

## Inhibitor-sensitive respiration

Figures 4E and S4G and Table S11 use [Birket et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3021997/table/T1/) (DOI 10.1242/jcs.072272). Copy the [template](birket_template.tsv) to `workbooks/birket.tsv` and transcribe the printed values. Preserve the row order, labels and UTF-8 tab-separated format.

| Fields | Format for matching the reference file |
|---|---|
| hESC and NSC flux, SEM and percentage of total respiration | One decimal place, except `8` for unidentified NSC flux and `100` for percentage totals |
| Sample counts | Integers |
| Reported P | Three decimal places, `NS` or `<0.001` |
| Missing values | Empty fields |

```bash
python3 production/restore.py --respiration workbooks/birket.tsv --check
make reproduce-publication
```

The validator compares uncompressed table contents with [reference hashes](local_inputs.tsv). The local inputs and generated outputs are excluded from version control.

## Full analysis from processed measurements

In a separate checkout, prepare the inputs above and download the following workbooks to `workbooks/`.

| Study | File |
|---|---|
| [Sharova, Table S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2644350/#supplementary-materials) · GSE13609 | `dsn030_dsn030_Table2.xls` |
| [Steinbrecht, Dataset EV1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11611909/#supplementary-materials) · GSE252199 | `44320_2024_73_MOESM3_ESM.xlsx` |
| [Steinbrecht, Figure 1 source data](https://pmc.ncbi.nlm.nih.gov/articles/PMC11611909/#supplementary-materials) · GSE252199 | `44320_2024_73_MOESM4_ESM.xlsx` |

Place the matching human [OmniPath](https://omnipathdb.org/) interaction graph at `cache/omnipath_interactions.tsv`. The original query parameters are unavailable. The [manifest](dataset_manifest.tsv) identifies the required snapshot by checksum. If the snapshot is unavailable, use the distributed network results and the figure reproduction workflow above.

```bash
python3 production/acquire.py --fetch
make data
make all
```

The downloader retrieves GSE75748, GSE269272, GSE153455, RefGene, GO Biological Process 2023 and the Varum Figure 3 JPEG. It checks each file against the reference digest before installation. See [reproducibility](../documentation/REPRODUCIBILITY.md) for version dependencies.
