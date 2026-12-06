"""Run integration benchmark on ggo_human IMC data.

Pipeline:
1. Load raw data (anndata.raw.h5ad)
2. Filter to protein markers (remove background/morphology channels)
3. Merge celltype labels from celltyped.labeled.h5ad
4. Run integration methods on appropriate data representations:
   - Arcsinh-based: Harmony, CytoVI, ComBat (on arcsinh X)
   - Raw-counts-based: scVI, scANVI (on raw counts)
   - Log1p z-score based: IMC Phenotyping, Z-score+Harmony (on raw counts, internally transformed)
5. Benchmark all embeddings with scib-style metrics
6. Generate post-integration QC report

Usage (on HPC — do NOT run on login node):
    cd /athena/elementolab/scratch/juk4007/sc_tools
    python projects/imc/ggo_human/scripts/run_integration_benchmark.py
"""

from __future__ import annotations

import logging
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

PROJECT = Path("projects/imc/ggo_human")

# Background, DNA intercalator, morphology — NOT protein markers
EXCLUDE_PATTERNS = [
    "80ArAr",
    "131Xe",
    "138Ba",
    "190BCKG",
    "190Pt",
    "192Pt",
    "208Pb",
    "DNA1",
    "DNA2",
    "area",
    "perimeter",
    "minor_axis_length",
    "major_axis_length",
    "eccentricity",
    "solidity",
]


def _is_protein_marker(name: str) -> bool:
    """Return True if var_name is a real protein marker, not background/morphology."""
    for pat in EXCLUDE_PATTERNS:
        if name.startswith(pat) or name == pat:
            return False
    return True


def _run_zscore_harmony(adata_raw, batch_key, roi_key="sample", z_score_cap=3.0):
    """User's workflow: log1p → per-ROI truncated z-score (±3SD) → Harmony → PCA.

    This replaces ComBat+scale in the ElementoLab pipeline with Harmony.
    """
    import anndata as ad_

    adata = adata_raw.copy()

    # Step 1: log1p on raw intensities
    x_max = float(adata.X.max())
    if x_max > 50:
        logger.info("Z-score+Harmony: log1p (X max=%.1f)", x_max)
        sc.pp.log1p(adata)
    else:
        logger.info("Z-score+Harmony: skipping log1p (X max=%.1f)", x_max)

    # Step 2: Per-ROI truncated z-score (±3SD)
    group_key = roi_key if roi_key in adata.obs.columns else batch_key
    logger.info("Z-score+Harmony: per-%s z-score (cap=±%.1f)", group_key, z_score_cap)
    groups = adata.obs[group_key].unique()
    parts = []
    for grp in groups:
        mask = adata.obs[group_key] == grp
        a_sub = adata[mask].copy()
        sc.pp.scale(a_sub, max_value=z_score_cap)
        a_sub.X[a_sub.X < -z_score_cap] = -z_score_cap
        parts.append(a_sub)
    adata_z = ad_.concat(parts)
    adata_z = adata_z[adata.obs_names].copy()
    adata.X = adata_z.X
    del adata_z, parts

    # Step 3: Global scale
    sc.pp.scale(adata)

    # Step 4: PCA
    n_comps = min(50, adata.n_vars - 1, adata.n_obs - 1)
    sc.tl.pca(adata, n_comps=n_comps)

    # Step 5: Harmony (replacing ComBat+scale)
    from sc_tools.pp.integrate import run_harmony

    run_harmony(adata, batch_key=batch_key, basis="X_pca", key_added="X_zscore_harmony")

    return adata.obsm["X_zscore_harmony"]


def main() -> None:
    # ── 1. Load raw data ────────────────────────────────────────────
    raw_path = PROJECT / "results" / "anndata.raw.h5ad"
    celltyped_path = PROJECT / "results" / "celltyped.labeled.h5ad"

    logger.info("Loading raw data: %s", raw_path)
    adata = ad.read_h5ad(raw_path)
    logger.info("Raw shape: %s", adata.shape)

    # ── 2. Filter to protein markers ────────────────────────────────
    protein_mask = [_is_protein_marker(v) for v in adata.var_names]
    adata = adata[:, protein_mask].copy()
    logger.info("After filtering to proteins: %s (%d markers)", adata.shape, adata.n_vars)
    logger.info("Protein markers: %s", adata.var_names.tolist())

    # ── 3. Arcsinh normalization (keep raw in layer) ─────────────────
    logger.info("Applying arcsinh(x/5) normalization")
    adata.layers["raw"] = adata.X.copy()
    adata.X = np.arcsinh(adata.X / 5.0).astype(np.float32)
    logger.info("X range after arcsinh: [%.3f, %.3f]", adata.X.min(), adata.X.max())

    # ── 4. Merge celltype labels ────────────────────────────────────
    logger.info("Loading celltype labels from %s", celltyped_path)
    ct = ad.read_h5ad(celltyped_path, backed="r")
    ct_obs = ct.obs[["celltype"]].copy()
    ct.file.close()

    common_cells = adata.obs_names.intersection(ct_obs.index)
    logger.info(
        "Cells: %d raw, %d celltyped, %d common",
        adata.n_obs,
        len(ct_obs),
        len(common_cells),
    )
    adata = adata[common_cells].copy()
    adata.obs["celltype"] = ct_obs.loc[common_cells, "celltype"]
    logger.info(
        "Final: %s, %d cell types: %s",
        adata.shape,
        adata.obs["celltype"].nunique(),
        adata.obs["celltype"].unique().tolist(),
    )

    # ── 5. PCA on arcsinh data (baseline) ─────────────────────────
    n_comps = min(40, adata.n_vars - 1)
    logger.info("Computing PCA with %d components", n_comps)
    sc.tl.pca(adata, n_comps=n_comps)

    # ── 6. Run integration methods ──────────────────────────────────
    batch_key = "sample"
    embedding_keys: dict[str, str] = {"Unintegrated (PCA)": "X_pca"}

    # --- Group A: Arcsinh-based methods (operate on arcsinh X) ---

    # Harmony on arcsinh
    try:
        from sc_tools.pp.integrate import run_harmony

        logger.info("Running Harmony (arcsinh)...")
        run_harmony(adata, batch_key=batch_key)
        embedding_keys["Harmony"] = "X_pca_harmony"
    except ImportError:
        logger.warning("harmonypy not installed, skipping Harmony")
    except Exception:
        logger.warning("Harmony failed", exc_info=True)

    # CytoVI / scVI on arcsinh (this is how people use it for IMC)
    try:
        from sc_tools.pp.integrate import run_cytovi

        logger.info("Running CytoVI (arcsinh, max_epochs=200)...")
        run_cytovi(adata, batch_key=batch_key, max_epochs=200, use_gpu="auto")
        embedding_keys["CytoVI (arcsinh)"] = "X_cytovi"
    except ImportError:
        logger.warning("scvi-tools not installed, skipping CytoVI")
    except Exception:
        logger.warning("CytoVI failed", exc_info=True)

    # ComBat on arcsinh
    try:
        from sc_tools.pp.integrate import run_combat

        logger.info("Running ComBat (arcsinh)...")
        adata_combat = adata.copy()
        run_combat(adata_combat, batch_key=batch_key)
        adata.obsm["X_pca_combat"] = adata_combat.obsm["X_pca_combat"]
        embedding_keys["ComBat"] = "X_pca_combat"
        del adata_combat
    except Exception:
        logger.warning("ComBat failed", exc_info=True)

    # --- Group B: Raw-counts-based methods (scVI/scANVI need raw) ---

    # scVI on raw counts (proper usage)
    try:
        from sc_tools.pp.integrate import run_scvi

        logger.info("Running scVI (raw counts, max_epochs=200)...")
        adata_raw = adata.copy()
        adata_raw.X = adata_raw.layers["raw"].copy()
        run_scvi(adata_raw, batch_key=batch_key, max_epochs=200, use_gpu="auto")
        adata.obsm["X_scVI_raw"] = adata_raw.obsm["X_scVI"]
        embedding_keys["scVI (raw)"] = "X_scVI_raw"

        # scANVI on top of scVI (semi-supervised with celltype labels)
        try:
            from sc_tools.pp.integrate import run_scanvi

            logger.info("Running scANVI (raw counts, from scVI, max_epochs=100)...")
            run_scanvi(
                adata_raw,
                batch_key=batch_key,
                labels_key="celltype",
                max_epochs=100,
                use_gpu="auto",
            )
            adata.obsm["X_scANVI_raw"] = adata_raw.obsm["X_scANVI"]
            embedding_keys["scANVI (raw)"] = "X_scANVI_raw"
        except Exception:
            logger.warning("scANVI failed", exc_info=True)

        del adata_raw
    except ImportError:
        logger.warning("scvi-tools not installed, skipping scVI/scANVI")
    except Exception:
        logger.warning("scVI failed", exc_info=True)

    # --- Group C: Log1p + z-score based methods (from raw, internally transformed) ---

    # IMC Phenotyping (log1p → z-score → ComBat → BBKNN → PCA)
    try:
        from sc_tools.pp.integrate import run_imc_phenotyping

        logger.info("Running IMC Phenotyping pipeline...")
        adata_imc = adata.copy()
        if "raw" in adata_imc.layers:
            adata_imc.X = adata_imc.layers["raw"].copy()
        run_imc_phenotyping(adata_imc, batch_key=batch_key, roi_key="sample")
        adata.obsm["X_pca_imc_phenotyping"] = adata_imc.obsm["X_pca_imc_phenotyping"]

        # Harmony on top of IMC phenotyping PCA
        try:
            from sc_tools.pp.integrate import run_harmony

            logger.info("Running Harmony on IMC Phenotyping PCA...")
            run_harmony(
                adata_imc,
                batch_key=batch_key,
                basis="X_pca_imc_phenotyping",
                key_added="X_imc_pheno_harmony",
            )
            adata.obsm["X_imc_pheno_harmony"] = adata_imc.obsm["X_imc_pheno_harmony"]
            embedding_keys["IMC Pheno + Harmony"] = "X_imc_pheno_harmony"
        except Exception:
            logger.warning("Harmony on IMC Phenotyping failed", exc_info=True)

        embedding_keys["IMC Phenotyping"] = "X_pca_imc_phenotyping"
        del adata_imc
    except Exception:
        logger.warning("IMC Phenotyping failed", exc_info=True)

    # Z-score + Harmony (user workflow: log1p → truncated z-score → Harmony, NO ComBat)
    try:
        logger.info("Running Z-score + Harmony pipeline...")
        adata_raw_copy = adata.copy()
        if "raw" in adata_raw_copy.layers:
            adata_raw_copy.X = adata_raw_copy.layers["raw"].copy()
        zscore_harmony_emb = _run_zscore_harmony(adata_raw_copy, batch_key=batch_key)
        adata.obsm["X_zscore_harmony"] = zscore_harmony_emb
        embedding_keys["Z-score + Harmony"] = "X_zscore_harmony"
        del adata_raw_copy
    except Exception:
        logger.warning("Z-score + Harmony failed", exc_info=True)

    logger.info("Embeddings available: %s", list(embedding_keys.keys()))

    # ── 7. Benchmark ────────────────────────────────────────────────
    from sc_tools.bm.integration import compare_integrations

    logger.info("Benchmarking %d embeddings...", len(embedding_keys))
    comparison_df = compare_integrations(
        adata,
        embedding_keys,
        batch_key=batch_key,
        celltype_key="celltype",
        include_unintegrated=False,
        use_scib="sklearn",
    )
    logger.info("Benchmark results:\n%s", comparison_df.to_string())

    # Save comparison table
    out_csv = PROJECT / "results" / "integration_benchmark.csv"
    comparison_df.to_csv(out_csv, index=False)
    logger.info("Saved comparison table: %s", out_csv)

    # ── 8. Generate post-integration QC report ──────────────────────
    figures_dir = PROJECT / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)

    # Compute UMAP from best integration embedding
    best_method = comparison_df.iloc[0]["method"]
    best_key = embedding_keys.get(best_method, "X_pca_harmony")
    if best_key not in adata.obsm:
        best_key = "X_pca"
    logger.info("Computing UMAP from best method: %s (%s)", best_method, best_key)
    sc.pp.neighbors(adata, use_rep=best_key)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=1.0)

    from sc_tools.qc.report import generate_post_integration_report

    report_path = generate_post_integration_report(
        adata,
        figures_dir,
        embedding_keys=embedding_keys,
        sample_col="sample",
        batch_key="sample",
        celltype_key="celltype",
        modality="imc",
        title="ggo_human IMC — Integration Benchmark",
        comparison_df=comparison_df,
    )
    if report_path:
        logger.info("Report generated: %s", report_path)
    else:
        logger.warning("Report generation returned None")

    # Save the benchmark adata
    out_h5ad = PROJECT / "results" / "adata.integration_benchmark.h5ad"
    logger.info("Saving benchmark adata to %s", out_h5ad)
    adata.write_h5ad(out_h5ad)
    logger.info("Done.")


if __name__ == "__main__":
    main()
