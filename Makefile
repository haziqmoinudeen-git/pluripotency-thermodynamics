SHELL=/bin/bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MPLBACKEND=Agg
export PYTHONNOUSERSITE=1
.PHONY: external environment data analysis figures tables verify all reproduce-publication init
environment:
	python3 -m venv .venv
	if command -v uv >/dev/null 2>&1; then uv pip install --python .venv/bin/python -r requirements.lock; else .venv/bin/python -m pip install -r requirements.lock; fi
init:
	mkdir -p figures/{main,supplementary,panels} mappings tables/{supplementary,machine_readable,main} main results reports/figure_data
external:
	python3 production/restore.py --check
figures: init external
	for f in production/fig[1-4].py production/supp.py; do python3 $$f || exit 1; done
tables: init external
	python3 production/build_tables.py
verify: init
	if [ "$(REFRESHED)" != 1 ]; then python3 production/validate_views.py; fi
	python3 production/check.py
reproduce-publication: external verify tables figures
	python3 production/check.py smoke
data:
	python3 production/acquire.py
analysis: init data
	mkdir -p handover_complete/figures/candidates
	if test -f workbooks/mmc7.xlsx; then python3 scripts/extract_final_inputs.py workbooks; fi
	for f in scripts/0[1-5]*py scripts/09_digitise_energy.py scripts/final_analysis.py;do python3 $$f || exit 1;done
	cp source_data/legacy/landscape_celltype_variants.csv results/
	python3 handover_complete/recover.py
all: analysis
	python3 production/refresh.py
	$(MAKE) REFRESHED=1 reproduce-publication
