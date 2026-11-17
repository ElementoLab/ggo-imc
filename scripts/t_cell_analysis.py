"""Figure 2: T cell / lymphocyte functional analysis for PANEL_G and PANEL_H."""

import imc_analysis as imc
import scanpy as sc
import scipy as sp
import matplotlib.pyplot as plt
import seaborn as sns

from utils import load_config, load_panels, save_figure, ensure_dir, CYTOKINE as cytokine


if __name__ == '__main__':
    metadata = load_config()
    adata_dict = load_panels(metadata)

    ensure_dir('figures/figure2/')

    # ------------------------------------------------------------------
    # PANEL_H — cytokine+ lymphocyte density
    # ------------------------------------------------------------------
    h_lymphocytes = sc.read(
        metadata['PANEL_H']['AnnData']['lymphocytes'],
        backup_url=metadata['PANEL_H']['AnnData']['lymphocytes_url'],
    )

    cytokine_expression = h_lymphocytes[:, cytokine].X.mean(axis=1)

    h_lymphocytes.obs['mean cytokine expression'] = cytokine_expression.tolist()
    h_lymphocytes.obs['cytokine+'] = (h_lymphocytes.obs['mean cytokine expression'] > 0).ravel().tolist()

    cytokine_density = imc.tl.celltype_density(h_lymphocytes, celltype='cytokine+', condition_keys=['pathology', 'radio'])
    imc.tl.grouped_mwu_test(cytokine_density, condition_keys=['pathology'])
    for pval in ['star', 'sci_not']:
        imc.pl.plot_mwu(
            cytokine_density,
            kind='bar',
            save_dir='figures/figure2/cytokine+_density/',
            pval_form=pval,
        )

    # ------------------------------------------------------------------
    # PANEL_G — pro-inflammatory and anti-inflammatory marker density
    # ------------------------------------------------------------------
    g_lymphocytes = sc.read(
        metadata['PANEL_G']['AnnData']['lymphocytes'],
        backup_url=metadata['PANEL_G']['AnnData']['lymphocytes_url'],
    )

    # Pro-inflammatory
    pro_inflammatory_markers = ['CCR4', 'CCR7', 'GranzymeB', 'CD27', 'CD28', 'ICOS', 'Tbet', '41BB']

    pro_inflammatory_marker_expression = g_lymphocytes[:, pro_inflammatory_markers].X.mean(axis=1)
    g_lymphocytes.obs['mean inflammatory marker expression'] = pro_inflammatory_marker_expression.tolist()
    g_lymphocytes.obs['pro_inflammatory_marker+'] = (
        g_lymphocytes.obs['mean inflammatory marker expression'] > 0
    ).ravel().tolist()

    pro_inflammatory_marker_density = imc.tl.celltype_density(
        g_lymphocytes, celltype='pro_inflammatory_marker+', condition_keys=['pathology', 'radio']
    )
    pro_inflammatory_marker_density = pro_inflammatory_marker_density[:, True]
    pro_inflammatory_marker_density.var.index = ['pro-inflammatory']
    imc.tl.grouped_mwu_test(pro_inflammatory_marker_density, condition_keys=['pathology'])
    for pval in ['star', 'sci_not']:
        imc.pl.plot_mwu(
            pro_inflammatory_marker_density,
            kind='bar',
            y_max=500,
            save_dir='figures/figure2/pro_inflammatory_cell_density/',
            pval_form=pval,
        )

    # Anti-inflammatory
    anti_inflammatory_markers = ['FoxP3', 'CTLA4', 'PD1', 'LAG3', 'TIM3']

    anti_inflammatory_marker_expression = g_lymphocytes[:, anti_inflammatory_markers].X.mean(axis=1)
    g_lymphocytes.obs['mean regulatory marker expression'] = anti_inflammatory_marker_expression.tolist()
    g_lymphocytes.obs['anti_inflammatory_marker+'] = (
        g_lymphocytes.obs['mean regulatory marker expression'] > 0
    ).ravel().tolist()

    anti_inflammatory_marker_density = imc.tl.celltype_density(
        g_lymphocytes, celltype='anti_inflammatory_marker+', condition_keys=['pathology', 'radio']
    )
    anti_inflammatory_marker_density = anti_inflammatory_marker_density[:, True]
    anti_inflammatory_marker_density.var.index = ['anti-inflammatory']
    imc.tl.grouped_mwu_test(anti_inflammatory_marker_density, condition_keys=['pathology'])
    for pval in ['star', 'sci_not']:
        imc.pl.plot_mwu(
            anti_inflammatory_marker_density,
            kind='bar',
            y_max=500,
            save_dir='figures/figure2/anti_inflammatory_cell_density/',
            pval_form=pval,
        )

    # ------------------------------------------------------------------
    # PANEL_G — T reg relative abundance (scatter + regression)
    # ------------------------------------------------------------------
    lymphocyte_density = imc.tl.celltype_density(
        g_lymphocytes, celltype='celltype', condition_keys=['pathology', 'radio']
    )
    lymphocyte_density_df = lymphocyte_density.to_df()

    fig, ax = plt.subplots(1, 1, figsize=(3, 3), dpi=300)
    sns.regplot(
        x='CD8 T', y='T reg', data=lymphocyte_density_df, ax=ax,
        color='#2b7bba', truncate=False,
        line_kws=dict(color='#2b7bba', linewidth=0.5, alpha=0.5),
        scatter_kws={'s': 0.5},
    )
    sns.regplot(
        x='CD4 T', y='T reg', data=lymphocyte_density_df, ax=ax,
        color='#3030fd', truncate=False,
        line_kws=dict(color='#3030fd', linewidth=0.5, alpha=0.5),
        scatter_kws={'s': 0.5},
    )

    ax.set_xlabel('')
    ax.set_ylabel('')

    r, p_ = sp.stats.spearmanr(lymphocyte_density_df['CD8 T'], lymphocyte_density_df['T reg'])
    ax.text(.05, .9, 'r={:.2f}, p={:.2g}'.format(r, p_), color='#2b7bba', transform=ax.transAxes)
    r, p_ = sp.stats.spearmanr(lymphocyte_density_df['CD4 T'], lymphocyte_density_df['T reg'])
    ax.text(.05, .8, 'r={:.2f}, p={:.2g}'.format(r, p_), color='#3030fd', transform=ax.transAxes)

    ax.set_xlim(0, 1000)
    ax.set_ylim(0, 80)
    sns.despine()
    save_figure('figures/figure2/T reg relative abundance.pdf', fig=fig)
