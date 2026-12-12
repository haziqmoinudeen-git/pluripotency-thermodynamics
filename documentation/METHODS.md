# Analysis structure

01_landscape computes programme weights, relative entropy and expression-weighted signalling entropy. The selected apparent fits use log2(TPM + 0.05) at 0, 1 and 8 h, a negative slope and R squared at least 0.5. The 02 modules retain programme, lineage, enrichment and induction controls. 03 compares pulse and chase conversions, including underpowered priming sets. 04 estimates length-dependent RNA replacement. 05 evaluates the stationary register and competing programmes.

final_analysis.py separately constructs the shared gene representation, expression-matched nulls, background-corrected retention, independent kinetic calculations, translation scenarios and ATP reconstruction. recover.py derives the matching, summary and sensitivity views. The embedding uses the earlier seed-zero PCA and UMAP implementation. Publisher summaries and selected cohorts have different denominators. An hourly replacement cost is not an observed amount of information erased.
