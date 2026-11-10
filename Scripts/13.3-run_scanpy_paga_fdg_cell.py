#!/usr/bin/env python3
"""
13.3-run_scanpy_paga_fdg_cell
=================

This script takes the spliced/unspliced Endocardium + Mesenchyme genotype-group
Seurat objects (re-embedded, converted to .h5ad by 13.2-loom_to_seurat_endo_mesen.Rmd)
and generates the PAGA graph (coarse-grained connectivity map between cell type
clusters), then uses this information to generate the FDG projections.

Mirrors 12.3-run_scanpy_paga_fdg_cell.py, updated to:
  - point at the 13.2-generated spliced/unspliced .h5ad objects
    (outDir/13-rna_velocity/{group_ID}/{group_ID}_spliced_endo_mesen_subset.h5ad)
    - the cell-cycle-genes-removed counterpart of 12.2/12.3's genotype-group
    objects (13.1/13.2 start from the no-cc source object, rather than
    12.1/12.2's cell-cycle-genes-retained object)
  - otherwise identical to 12.3: loop over the two genotype groups
    ("control"/"ko"), time points (E11/E12) pooled within each genotype

Author: Melanie Smith
Email:  melanie.smith@adelaide.edu.au
Date:   2026-09-22

Usage:
    python 13.3-run_scanpy_paga_fdg_cell.py

Notes:
    - Main libraries used: scanpy, matplotlib
    - Python version: >= 3.9 recommended
"""

#-----------------------------------------------------------------------------------
#   Import core libraries
#-----------------------------------------------------------------------------------

import scanpy as sc # single-cell analysis toolkit
import matplotlib.pyplot as plt
import os
import warnings

#-----------------------------------------------------------------------------------
#   Params
#-----------------------------------------------------------------------------------

group_names = ["control", "ko"]

base_dir = "/home/melanie-smith/workDir/sophieWiszniak/20251104_sophieWiszniak_ncc_pa/outDir/13-rna_velocity"
out_dir  = "/home/melanie-smith/workDir/sophieWiszniak/20251104_sophieWiszniak_ncc_pa/outDir/13-rna_velocity"

# Label used only in output filenames, matching the existing project convention
# (see CLAUDE.md: "..._counts_{count_level}_celltypes..."). Fixed here since every
# 13.2 object is the spliced/unspliced subset - not a variable choice as in the
# archived version of this script.
count_level = "spliced_unspliced"

pc_range = [10, 15, 20, 30]         # PCs considered - sliced from X_pca_spliced (50 dims available)
neighbour_range = [15, 25, 30, 50]

#-----------------------------------------------------------------------------------
# Create embeddings for dynamic velocity modelling - PAGA informed Force Directed Graph
# Loops over both genotype-group objects (control, ko), rather than processing one
# sample at a time as in the archived version.
# Save output for all permutations.
#-----------------------------------------------------------------------------------

for group_ID in group_names:

    print(f"\n=== Processing: {group_ID} ===")

    adata = sc.read_h5ad(os.path.join(base_dir, group_ID, f"{group_ID}_spliced_endo_mesen_subset.h5ad"))
    print(adata)
    print(adata.layers.keys())       # at least 'counts_RNA'
    print(adata.obsm.keys())         # X_pca_spliced, X_umap_spliced

    # new_celltypes still carries the full cell-type category list from before the
    # 13.1 Endocardium/Mesenchyme subsetting (e.g. Myocardium, VSMC, Epicardium),
    # even though only a couple of those categories have cells in this object. PAGA
    # sizes its group-position array off the declared categories, so leftover unused
    # levels cause an out-of-bounds index in sc.pl.paga() - drop them first.
    adata.obs["new_celltypes"] = adata.obs["new_celltypes"].cat.remove_unused_categories()

    # REMOVED: sc.tl.pca() call removed to preserve the pre-computed spliced
    # PCA from Seurat (X_pca_spliced, 13.2). Running sc.tl.pca() here would
    # compute a fresh PCA on the full, unscaled, non-variable-feature-selected
    # gene matrix in adata.X, discarding the variable feature selection and
    # scaling performed in Seurat (see 10.4-run_scanpy_paga_fdg_cell.py for
    # the same fix applied to the per-sample pipeline).

    # Create output directory if it doesn't exist
    save_dir = os.path.join(out_dir, group_ID, "scanpy_output", "celltypes")
    os.makedirs(save_dir, exist_ok=True)

    n_failed = 0
    n_paga_plot_skipped = 0

    for n_pcs in pc_range:
        for n_neighbours in neighbour_range:

            # Each (n_pcs, n_neighbours) combination is wrapped so that a single
            # failure doesn't halt the sweep for the rest of the group's combinations.
            try:
                adata_test = adata.copy()

                # use_rep points to the Seurat-computed, variable-feature-selected,
                # scaled spliced PCA (X_pca_spliced); n_pcs slices its first n dims
                sc.pp.neighbors(adata_test, n_pcs=n_pcs, n_neighbors=n_neighbours, use_rep='X_pca_spliced')

                # Compute PAGA connectivities - kept regardless of whether the
                # diagnostic plot below succeeds, since the connectivity value
                # itself (eg. weak connectivity in ko) is a useful result
                # in its own right.
                sc.tl.paga(adata_test, groups="new_celltypes")

                # Plot & SAVE PAGA - isolated in its own try/except. With only two
                # broad cell-type groups, the connectivity between them can be at
                # or below the plotting threshold (a real "no significant
                # connectivity" result rather than an error), which crashes
                # sc.pl.paga() in this scanpy version. That failure should only
                # cost us the PAGA diagnostic plot, not the FDG/export below -
                # FDG is now seeded from PCA coordinates rather than PAGA
                # positions, so it no longer depends on this plot succeeding.
                try:
                    sc.pl.paga(
                        adata_test,
                        threshold=0.01,
                        color="new_celltypes",
                        node_size_scale=4,
                        fontsize=5,
                        title=f"PAGA – {group_ID} – pcs={n_pcs}, neighbours={n_neighbours}, counts={count_level}",
                        show=False
                    )

                    plt.savefig(
                        os.path.join(save_dir, f"paga_pcs{n_pcs}_neighbours{n_neighbours}_counts_{count_level}_celltypes.png"),
                        bbox_inches="tight",
                        dpi=150
                    )
                    plt.close()  # Clean up this figure immediately

                except Exception as e:
                    n_paga_plot_skipped += 1
                    plt.close("all")
                    warnings.warn(
                        f"{group_ID} — pcs={n_pcs}, neighbours={n_neighbours}: "
                        f"PAGA plot skipped (likely no significant connectivity): {e}"
                    )

                # Compute and plot FDG - seeded from the existing spliced PCA
                # coordinates rather than PAGA positions. With only two broad
                # cell-type groups, PAGA-seeding offers little benefit over a
                # PCA-based start, and using the same, PAGA-independent
                # initialisation for both groups keeps them directly
                # comparable regardless of how strong their PAGA connectivity is.
                sc.tl.draw_graph(adata_test, init_pos="X_pca_spliced")
                sc.pl.embedding(
                    adata_test,
                    basis='draw_graph_fa',  # explicit basis (no X_ prefix needed)
                    color="new_celltypes",
                    title=f"FDG – {group_ID} – pcs={n_pcs}, neighbours={n_neighbours}, counts={count_level}",
                    legend_loc="right margin",
                    legend_fontsize=8,
                    size=18,
                    frameon=False,
                    show=False
                )

                plt.savefig(
                    os.path.join(save_dir, f"fdg_pcs{n_pcs}_neighbours{n_neighbours}_counts_{count_level}_celltypes.png"),
                    bbox_inches="tight",
                    dpi=150
                )
                plt.close()

                # write out the adata object for use in the RNA Velocity workflow
                adata_test.write_h5ad(
                    os.path.join(save_dir, f"{group_ID}_fdg_pcs{n_pcs}_neighbours{n_neighbours}_counts_{count_level}_celltypes.h5ad"),
                    compression="gzip"
                )

            except Exception as e:
                n_failed += 1
                plt.close("all")  # make sure no partially-drawn figure is left open
                warnings.warn(
                    f"{group_ID} — pcs={n_pcs}, neighbours={n_neighbours} failed: {e}"
                )

    n_total = len(pc_range) * len(neighbour_range)
    print(
        f"Finished: {group_ID} ({n_failed} of {n_total} combinations failed, "
        f"{n_paga_plot_skipped} of {n_total} PAGA plots skipped)"
    )
