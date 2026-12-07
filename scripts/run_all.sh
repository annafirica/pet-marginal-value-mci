#!/usr/bin/env bash
# Reproduce every number in results/ from the raw ADNI and OASIS-3 downloads.
# Expects data/adni_raw/ and data/oasis3_raw/ to exist.
# Runtime on 2 cores: v1 ~25 min; v2 ladder ~1 h per tracer; v3 ~30 min; the two optional refitting
# bootstraps (PMV_REFIT=1) several hours each.
set -euo pipefail
cd "$(dirname "$0")/.."
export PMV_PROJECT="${PMV_PROJECT:-$PWD}"

echo "== 03  build analysis datasets (primary + sensitivity variants) =="
python3 scripts/03_build_dataset.py
PMV_WINDOW=180 PMV_TAG=win180    python3 scripts/03_build_dataset.py
PMV_ANCHOR=index PMV_TAG=idxanchor python3 scripts/03_build_dataset.py
PMV_EVENT=two  PMV_TAG=twovisit  python3 scripts/03_build_dataset.py

echo "== 04  primary nested comparison =="
python3 scripts/04_model.py primary
for t in win180 idxanchor twovisit; do
  echo "== 04  sensitivity: $t =="
  PMV_FAST=1 python3 scripts/04_model.py "$t"
done

echo "== 05  secondary analyses =="
python3 scripts/05_secondary.py primary

echo "== 06  OASIS-3 external check =="
python3 scripts/06_oasis3.py
PMV_OASIS_WINDOW=730 python3 scripts/06_oasis3.py

echo "== 03  per-tracer samples for the v2 ladder =="
PMV_PET=amy python3 scripts/03_build_dataset.py
PMV_PET=fdg python3 scripts/03_build_dataset.py

echo "== 08  comparator ladder (v2) =="
python3 scripts/08_ladder.py amy
python3 scripts/08_ladder.py fdg

# 09 refits the whole pipeline inside every bootstrap resample. Slow (hours); set PMV_REFIT=1 to run.
if [ "${PMV_REFIT:-0}" = "1" ]; then
  python3 scripts/09_refit_bootstrap.py fdg 300
  python3 scripts/09_refit_bootstrap.py amy 200
fi

echo "== 10  figures (v1/v2) =="
python3 scripts/10_figures.py

echo "== 11-14  v3: clinic comparator, decision and cost, time-to-event, plasma =="
for t in amy fdg; do python3 scripts/11_clinic_comparator.py $t; done
python3 scripts/12_decision_cost.py
for t in amy fdg; do python3 scripts/13_survival.py $t; done
for t in amy fdg; do python3 scripts/14_plasma.py $t; done

# 16 refits the decision models inside every bootstrap resample (hours). Set PMV_REFIT=1 to run.
if [ "${PMV_REFIT:-0}" = "1" ]; then
  python3 scripts/16_refit_decision.py fdg 200
  python3 scripts/16_refit_decision.py amy 200
fi

echo "== 15, 17  v3 figures and tables =="
python3 scripts/15_figures_v3.py
python3 scripts/17_tables.py

echo "== 07  summary table =="
python3 scripts/07_summary.py

echo "== done. Aggregate results in results/, subject-level data in derived/ (gitignored). =="
