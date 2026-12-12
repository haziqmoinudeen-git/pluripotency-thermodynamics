"""Reduce the published Sharova and Steinbrecht workbooks to analysis columns."""
from argparse import ArgumentParser
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

parser = ArgumentParser(description=__doc__)
parser.add_argument("workbooks", type=Path)
inputs = parser.parse_args().workbooks
output = Path(__file__).resolve().parents[1] / "research/final_inputs"

sharova = pd.read_excel(inputs / "dsn030_dsn030_Table2.xls", header=None, skiprows=6,
                        usecols=[0, 1, 2, 4, 5, 16, 18, 19])
sharova.columns = ["probe", "gene", "LIF+", "LIF withdrawal", "Retinoic acid",
                   "LIF+ points", "LIF withdrawal points", "Retinoic acid points"]
sharova.dropna(subset=["probe"]).to_csv(output / "sharova_s2.tsv.gz", sep="\t", index=False)

columns = {"rate_Whole-cell (direct)": "direct_per_min",
           "rate_Whole-cell (model-derived)": "model_per_min"}
kinetics = pd.read_excel(inputs / "44320_2024_73_MOESM3_ESM.xlsx", sheet_name="Data",
                         usecols=["gene_id", *columns]).rename(columns=columns)
pools = pd.read_excel(inputs / "44320_2024_73_MOESM4_ESM.xlsx", sheet_name="TPM2 - TPM2",
                      header=1, usecols=["gene_id", "Whole-cell"]).rename(columns={"Whole-cell": "whole_tpm"})
book = load_workbook(inputs / "44320_2024_73_MOESM4_ESM.xlsx", read_only=True, data_only=True)
records = [(gene, rep, float(whole)) for gene, time, rep, _, _, _, whole in
           book["TPM1 - TPM1"].iter_rows(min_row=2, values_only=True)
           if time == 0 and whole is not None]
book.close()
starting = pd.DataFrame(records, columns=["gene_id", "rep", "tpm"])
wide = starting.pivot(index="gene_id", columns="rep", values="tpm").fillna(0)
pools = pools.merge(wide.mean(axis=1).rename("t0_tpm"), on="gene_id", how="outer",
                    validate="one_to_one")
pools.merge(kinetics, on="gene_id", how="left", validate="one_to_one").to_csv(
    output / "steinbrecht_kinetics.tsv.gz", index=False, sep="\t")

baseline_columns = {"UniProt":"uniprot", "Protein_k":"self_rate", "Protein_R2":"self_r2",
                    "Protein_CopyNumber":"copies_per_cell", "Length":"length_aa", "MW":"mass_da"}
exit_columns = {"UniProt":"uniprot", "Protein_k_Differentiation":"exit_rate",
                "Protein_R2_Differentiation":"exit_r2"}
baseline = pd.read_excel(inputs / "mmc5.xlsx", usecols=list(baseline_columns)).rename(columns=baseline_columns)
exit_data = pd.read_excel(inputs / "mmc7.xlsx", usecols=list(exit_columns)).rename(columns=exit_columns)
baseline.merge(exit_data, on="uniprot", how="outer", validate="one_to_one").to_csv(
    output / "alamillo_proteins.tsv.gz", sep="\t", index=False)
