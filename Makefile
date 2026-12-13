# Reproduce the manuscript statistics (not the image-processing pipeline; see Snakefile for that).
# Inputs (not in git): results/*.h5ad and metadata/ from the Zenodo deposit. Run from the repo root.
#   make env     # create a venv with pinned packages
#   make stats   # re-run the headline fibroblast/IAC analyses (~2 min)
#   make check   # compare regenerated outputs with the checksums recorded in repro/stats_outputs.md5
PY ?= python3
STATS = crosspanel_replication fibroblast_claim fibroblast_adjusted incremental_value science_upgrades

.PHONY: env stats check test
env:
	$(PY) -m venv .venv && .venv/bin/pip install -r requirements-manuscript.txt

stats:
	@for s in $(STATS); do echo "== $$s"; $(PY) -W ignore -I scripts/scratch/$$s.py > /dev/null || exit 1; done

check:
	$(PY) -I scripts/check_outputs.py

test:
	$(PY) -m pytest -q tests
