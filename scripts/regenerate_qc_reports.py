"""Regenerate QC HTML reports from existing GGO Human IMC checkpoints.

Smoke-tests newly upgraded report templates without re-running any processing.
Loads each h5ad file and calls the appropriate report generator.

Usage:
    python projects/imc/ggo_human/scripts/regenerate_qc_reports.py
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np
import scanpy as sc

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

ROOT = Path(__file__).resolve().parents[4]  # sc_tools repo root

RESULTS_DIR = ROOT / "projects/imc/ggo_human/results"
OUTPUT_DIR  = ROOT / "projects/imc/ggo_human/figures/QC"

RAW_H5AD        = RESULTS_DIR / "anndata.raw.h5ad"
INTEGRATION_H5AD = RESULTS_DIR / "quant.harmony.umap.h5ad"
CELLTYPED_H5AD  = RESULTS_DIR / "celltyped.labeled.h5ad"

SAMPLE_COL   = "sample"
MODALITY     = "imc"
CLUSTER_KEY  = "leiden"          # not present in integration checkpoint — handled gracefully
CELLTYPE_KEY = "celltype"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    stream=sys.stdout,
)
logger = logging.getLogger(__name__)

generated: list[str] = []
failed:    list[str] = []


# ---------------------------------------------------------------------------
# 1. Pre-filter QC report  (anndata.raw.h5ad)
# ---------------------------------------------------------------------------

logger.info("=== [1/3] Pre-filter QC report ===")
try:
    import sc_tools.qc as qc
    from sc_tools.qc.report import generate_pre_filter_report

    logger.info("Loading %s ...", RAW_H5AD)
    adata_raw = sc.read_h5ad(RAW_H5AD)
    logger.info("  n_obs=%d  n_vars=%d", adata_raw.n_obs, adata_raw.n_vars)

    # IMC data has protein intensities rather than RNA counts.
    # Synthesise the required QC columns so compute_sample_metrics can run.
    if "total_counts" not in adata_raw.obs.columns:
        logger.info("  Synthesising total_counts / n_genes_by_counts from X ...")
        X = adata_raw.X
        if hasattr(X, "toarray"):
            X = X.toarray()
        X = np.asarray(X, dtype=float)
        adata_raw.obs["total_counts"]      = X.sum(axis=1)
        adata_raw.obs["n_genes_by_counts"] = (X > 0).sum(axis=1)

    metrics    = qc.compute_sample_metrics(adata_raw, sample_col=SAMPLE_COL, modality=MODALITY)
    classified = qc.classify_samples(metrics, modality=MODALITY)

    out_path = generate_pre_filter_report(
        adata_raw,
        metrics=metrics,
        classified=classified,
        output_dir=OUTPUT_DIR,
        sample_col=SAMPLE_COL,
        modality=MODALITY,
        title="GGO Human IMC — Pre-filter QC",
    )
    logger.info("  GENERATED: %s", out_path.name)
    generated.append(out_path.name)

except Exception as exc:
    logger.error("  FAILED (pre-filter): %s", exc, exc_info=True)
    failed.append(f"pre_filter_qc: {exc}")


# ---------------------------------------------------------------------------
# 2. Post-integration QC report  (quant.harmony.umap.h5ad)
# ---------------------------------------------------------------------------

logger.info("=== [2/3] Post-integration QC report ===")
try:
    from sc_tools.qc.report import generate_post_integration_report

    logger.info("Loading %s ...", INTEGRATION_H5AD)
    adata_integ = sc.read_h5ad(INTEGRATION_H5AD)
    logger.info("  n_obs=%d  n_vars=%d  obsm=%s", adata_integ.n_obs, adata_integ.n_vars,
                list(adata_integ.obsm.keys()))

    out_path = generate_post_integration_report(
        adata_integ,
        output_dir=OUTPUT_DIR,
        sample_col=SAMPLE_COL,
        cluster_key=CLUSTER_KEY,   # absent → cluster distribution section is skipped
        modality=MODALITY,
        title="GGO Human IMC — Post-integration QC",
    )
    logger.info("  GENERATED: %s", out_path.name)
    generated.append(out_path.name)

except Exception as exc:
    logger.error("  FAILED (post-integration): %s", exc, exc_info=True)
    failed.append(f"post_integration_qc: {exc}")


# ---------------------------------------------------------------------------
# 3. Post-celltyping QC report  (celltyped.labeled.h5ad)
# ---------------------------------------------------------------------------

logger.info("=== [3/3] Post-celltyping QC report ===")
try:
    from sc_tools.qc.report import generate_post_celltyping_report

    logger.info("Loading %s ...", CELLTYPED_H5AD)
    adata_ct = sc.read_h5ad(CELLTYPED_H5AD)
    logger.info("  n_obs=%d  n_vars=%d  obs_cols=%s", adata_ct.n_obs, adata_ct.n_vars,
                list(adata_ct.obs.columns))

    # Use cluster_1.0 as the cluster key if leiden is absent
    effective_cluster_key = CLUSTER_KEY
    if CLUSTER_KEY not in adata_ct.obs.columns:
        for candidate in ["cluster_1.0", "cluster_0.5", "cluster_1.5"]:
            if candidate in adata_ct.obs.columns:
                effective_cluster_key = candidate
                logger.info("  leiden absent; using cluster_key=%r", effective_cluster_key)
                break

    out_path = generate_post_celltyping_report(
        adata_ct,
        output_dir=OUTPUT_DIR,
        celltype_key=CELLTYPE_KEY,
        sample_col=SAMPLE_COL,
        cluster_key=effective_cluster_key,
        modality=MODALITY,
        title="GGO Human IMC — Post-celltyping QC",
    )
    logger.info("  GENERATED: %s", out_path.name)
    generated.append(out_path.name)

except Exception as exc:
    logger.error("  FAILED (post-celltyping): %s", exc, exc_info=True)
    failed.append(f"post_celltyping_qc: {exc}")


# ---------------------------------------------------------------------------
# 4. Report index
# ---------------------------------------------------------------------------

logger.info("=== [4/4] Building report index ===")
try:
    from sc_tools.bm.report import generate_report_index

    index_path = generate_report_index(OUTPUT_DIR, project_name="GGO Human IMC")
    logger.info("  index.html created: %s", index_path)
    index_created = True
except Exception as exc:
    logger.error("  FAILED (index): %s", exc, exc_info=True)
    index_created = False


# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------

print("\n" + "=" * 60)
print("SUMMARY")
print("=" * 60)
print(f"Generated ({len(generated)}):")
for name in generated:
    print(f"  + {name}")
if failed:
    print(f"\nFailed ({len(failed)}):")
    for msg in failed:
        print(f"  - {msg}")
print(f"\nindex.html created: {index_created}")
print("=" * 60)
