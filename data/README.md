# Local inputs

Run commands from the repository root with the environment active. The offline route is `make verify`. See [rights](../THIRD_PARTY_NOTICES.md), [file manifest](dataset_manifest.tsv) and [distributed views](source_views.tsv).

## Restore only the omitted plotting tables

1. Review [Alamillo et al.](https://doi.org/10.1016/j.crmeth.2025.101104), PMC12296481, and obtain the two supplementary workbooks for permitted use. Run the commands below or save [mmc5.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12296481.1/mmc5.xlsx) and [mmc7.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12296481.1/mmc7.xlsx) under workbooks/ and skip the first command.

       python3 production/fetch_protein.py
       python3 production/restore.py --protein workbooks

   These local views supply 3F, S4B–D and S9. Existing extracted data can instead be passed with `--extracted research/final_inputs/alamillo_proteins.tsv.gz`.

2. For 4E, S4G and S11 obtain [Birket et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3021997/table/T1/) (DOI 10.1242/jcs.072272). For permitted local use copy [the blank template](birket_template.tsv) to workbooks/birket.tsv and enter the printed values. Keep the template row order and labels. Columns are hESC flux, SEM, sample count, corresponding NSC values, reported P and each percentage of total respiration. Use a decimal point and one decimal place for fluxes, SEM and percentages, except integer 8 in the unidentified NSC flux and integer 100 for totals. Use integer counts, P with three decimals, NS or <0.001 and empty fields for absent values. Save UTF-8 tab-separated text.

       python3 production/restore.py --respiration workbooks/birket.tsv --check
       make reproduce-publication

The validator compares the uncompressed bytes to [archived digests](local_inputs.tsv). No original table travels in this repository. Generated figures, tables and local inputs stay ignored. Use a clean checkout for a full run.

## Rebuild from processed upstream studies

In addition to the above obtain [Sharova Table S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2644350/#supplementary-materials) as workbooks/dsn030_dsn030_Table2.xls and [Steinbrecht Dataset EV1 and Figure 1 source data](https://pmc.ncbi.nlm.nih.gov/articles/PMC11611909/#supplementary-materials) as workbooks/44320_2024_73_MOESM3_ESM.xlsx and workbooks/44320_2024_73_MOESM4_ESM.xlsx respectively. GSE13609 and GSE252199 document the experiments. The workbooks contain the processed measurements.

The historical human OmniPath interactions snapshot must match the manifest digest at cache/omnipath_interactions.tsv. Consult [OmniPath](https://omnipathdb.org/) for the matching snapshot. The original request parameters are unknown. A current graph may differ. Without that snapshot use the supplied network results and stop before the full run.

    python3 production/acquire.py --fetch
    make data
    make all

The opt-in downloader checks GSE75748, GSE269272, GSE153455, RefGene, GO Biological Process 2023 and the Varum Figure 3 JPEG against fixed digests. See the manifest for exact URLs and destinations. Do not bypass failures on changed source files.
