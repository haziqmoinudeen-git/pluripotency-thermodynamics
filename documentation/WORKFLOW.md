# Workflow

The original dataset search considered assay compatibility, temporal coverage and kinetic measurements. The chosen arrest, metabolic labelling, differentiation and respiration studies address complementary questions. Study selection was exploratory. There was no exhaustive preregistered search. Curated marker definitions and all study IDs are retained. Internet discovery and historical article-retrieval logs are outside the numerical pipeline.

Use make verify for the short calculation checks. make figures and make tables require the local tables described in data/README.md. make analysis runs the numbered scripts in order and the second-generation pipeline. The historical layouts in scripts/06_figures.py and handover_complete/recover.py are never manuscript masters. Only production/fig1.py through fig4.py and supp.py render the publication set.
