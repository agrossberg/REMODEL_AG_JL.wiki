# Summary

The cell-projection notebook (v3) assigns each single-cell transcriptome a time post-injury by placing it on a reference trajectory derived from multi-organ spatial transcriptomics. We evaluated each step of v3 on the notexin scRNA-seq dataset, in which the collection time of every mouse is recorded. On notexin fibroblasts, v3 estimates have a mean absolute error (MAE) of 41 h per mouse. Modifying individual steps reduces the MAE to 29 h. A revised approach (v4), in which the reference trajectory is derived from the notexin scRNA-seq dataset and time is estimated per mouse, achieves an MAE of 10–26 h across seven cell types under leave-one-mouse-out validation.

Applied to the VML scRNA-seq dataset, v4 shows that day-7 fibroblasts, endothelial cells and satellite cells exhibit 0–7% of the transcriptional change observed in notexin cells at day 7. VML macrophages exhibit 32% (3 mm) to 66% (2 mm) of this change and are the only cell type with an informative time estimate. The VML scRNA-seq dataset contains one sample (two pooled mice) per defect size and timepoint; inter-animal variation therefore cannot be estimated, and differences between the 2 mm and 3 mm defects cannot be tested statistically.


***

# Background 

After muscle injury, cells undergo transcriptional changes. The REMODEL project has characterized these changes across seven organs as a reference trajectory of gene expression over the first 14 days post-injury. The aim of cell projection is to place individual muscle cell types on this trajectory in order to address two questions:

1. Do cells from a poorly regenerating injury (volumetric muscle loss, VML) progress along the same trajectory, and at the same rate, as cells from a regenerating injury (notexin)?
2. Do VML cells express transcriptional programs that are not part of the reference trajectory?

***


# Data
## Injury Models

| Injury model | Procedure | Outcome |
| --- | --- | --- |
| Notexin | Intramuscular injection of notexin, a snake venom myotoxin that lyses myofibres while preserving the extracellular matrix | Complete regeneration; used here as the reference for normal regeneration |
| VML | Full-thickness biopsy-punch defect (2 mm or 3 mm) in the quadriceps | 2 mm defects regenerate partially; 3 mm defects show persistent fibrosis |


## Datasets

| Dataset | Assay | Injury model | Timepoints (days) | Samples | Source |
| --- | --- | --- | --- | --- | --- |
| Multi-organ Visium dataset | Spatial transcriptomics (10x Visium); each spot comprises several cells | Organ-specific; muscle samples are VML | 0–14 | 87 (16 studies, 7 organs; 8 muscle) | REMODEL compilation |
| Notexin scRNA-seq dataset | Single-cell RNA-seq | Notexin, tibialis anterior | 0, 1, 2, 3.5, 5, 7 | 65 mice: young (4–7 months), old (20 months), geriatric (26 months) | [Walter et al. 2024](https://www.nature.com/articles/s43587-024-00756-3), compiling GSE143437, GSE162172 and GSE232106 |
| VML scRNA-seq dataset | Single-cell RNA-seq | VML, quadriceps, 2 mm and 3 mm | 0, 7, 14, 28, 42 | 1 sample per defect size and timepoint, each pooled from 2 mice (3–4 months) | [Larouche et al. 2022](https://doi.org/10.1073/pnas.2111445119), GSE163376 |

The scRNA-seq data are stored in `Original_Work_DM/MuscleObjects` as cell-type-specific AnnData objects (fibroblasts, macrophages, endothelial cells, satellite cells, dendritic cells, myonuclei, T cells). Objects prefixed `walter_` contain notexin cells only; objects suffixed `_both` contain notexin and VML cells. Each object holds log-normalised expression (counts per 10,000, log1p) and per-cell metadata, including sample, age and collection time.

Two properties of scRNA-seq data are relevant to the analyses below. First, each cell is a sparse sample of its transcriptome, so single-cell profiles are noisy; averaging cells from the same mouse (pseudobulk) yields more stable profiles. Second, enzymatic dissociation induces a stress-response gene program in all cells, independent of injury.

***


## Reference Trajectory 

A natural cubic spline in log(time + 1) with an organ-specific intercept was fitted to the pseudobulk expression of each of 12,609 genes across the 87 samples of the multi-organ Visium dataset. The 3,327 genes with a significant time effect constitute the reference trajectory, evaluated on a grid from 0 to 336 h (`Original_Work_DM/tmp/spline-models-export_fit_matrix.csv`). Muscle contributes two uninjured and six VML samples (days 7 and 14); the shape of the trajectory over the first week is therefore determined primarily by the other organs.

***


## The original cell-projection(v3) method 

`Original_Work_DM/cellprojection/CellProjection-v3.ipynb` projects one cell-type-specific scRNA-seq object at a time:

1. Load the reference trajectory and the scRNA-seq object 
2. Retain genes that pass mean-expression and dispersion thresholds in the input object, and centre each gene on its mean across the input object 
3. Compute principal components (PCs) of the reference trajectory, retain two, and project cells into this space 
4. Regress the number of detected genes per cell (`nFeature_RNA`) out of the cell coordinates, and classify cells as resting or regenerating with a two-component Gaussian mixture model on distance from the uninjured state 
5. Assign each regenerating cell the time of the nearest point on the trajectory; record the distance to that point as the residual 

Steps 2–5:

```python
# lines 19-24 (_project_cells): centre trajectory and cells, fit PCA on the trajectory, project cells
F_c = F_sub - F_sub.mean(axis=0)
E_c = E     - E.mean(    axis=0)
pca      = PCA(n_components=n_pcs)          # n_pcs = 2 in the saved run (cell 6)
traj_pcs = pca.fit_transform(F_c)
cell_pcs = (E_c - pca.mean_) @ pca.components_.T

# lines 251-252 (project_to_trajectory): nearest trajectory point per cell
best_idx    = sq_dists.argmin(axis=1)
t_star      = times[best_idx]
```

Three limitations of v3: estimated and actual times are correlated but not equal; cell-type frequencies are not modelled; ambient RNA may affect projections

***


## Data integrity

All objects in `Original_Work_DM/MuscleObjects` were compared with the corresponding GEO sample records.

<img width="750" height="425" alt="02_duplicate_sample" src="https://github.com/user-attachments/assets/b621eb3f-f780-49f4-a8b2-fa673480df45" />

**Figure 1.** Pseudobulk expression of the two VML uninjured samples in `fib_both.h5ad`. Every gene has identical values in both samples (Pearson r = 1.000), and the cell barcodes are identical.

| Observation | Consequence | Status |
| --- | --- | --- |
| `Uninjured_R2` is an exact copy of `uninjured` (identical barcodes and expression) in every `_both` object | The VML scRNA-seq dataset appears to contain two uninjured replicates but contains one | Addressed in v4: duplicate samples identified from expression and removed |
| A distinct second uninjured sample (GSM5061892) and a female day-7 3 mm sample (GSM4977802) are deposited on GEO but absent from all objects | The only additional VML replicates are unavailable to the analysis | Requires data: download, processing and annotation |
| `mac_both.h5ad`: VML cells have no `Time.Point` value | The v3 filter `adata[adata.obs['Time.Point']<15]` (cell 2, line 8) removes all 3,954 VML macrophages | Addressed in v4: collection times parsed from sample identifiers |
| `both_sc.h5ad`: `Time.Point` is stored as text with mixed units ("5", "672h"); defect sizes are stored in `Age.Word` | The same filter cannot be applied | Addressed in v4: single numeric time column |
| Sex is encoded as 0/1 in `walter_` objects and F/M in `_both` objects; geriatric samples are labelled `26mo_` or `Ger_` | Samples cannot be matched across cell types | Addressed in v4: encodings harmonised |
| The notexin scRNA-seq dataset includes three age groups; VML mice are 3–4 months | Regeneration is slower in aged mice, which shifts apparent time | Addressed in v4: age included as a covariate |
| Ambient RNA was removed with SoupX (notexin) and CellBender (VML); median UMIs per cell differ several-fold between studies | Technical differences may be confounded with biological ones | Partially addressed in v4: sequencing depth evaluated as a covariate; VML assigned a separate baseline |

---

## Evaluation of v3 components

Each subsection describes the v3 implementation, the rationale for evaluating it, the result, and the proposed modification.

### Centring on the mean of the input object

**Implementation**:

```python
F_c = F_sub - F_sub.mean(axis=0)   # trajectory centred on its mean over 0-336 h
E_c = E     - E.mean(axis=0)       # cells centred on the mean of the input object
```

**Rationale.** The trajectory mean and the mean of the input object are treated as equivalent. The latter depends on the timepoints and cell states represented in the input object, so the estimate for a given cell may depend on the other cells analysed with it.

**Result.** When each notexin mouse is projected individually, uninjured mice are assigned a median of 157 h (Figure 2). Removing day-0 and day-1 cells from the input object changes the estimates for the same day-2 and day-3.5 cells by 13–15 h.

<img width="750" height="425" alt="03_issue1_centering" src="https://github.com/user-attachments/assets/9e87967b-4dea-427c-95b6-91200506a3bb" />

**Figure 2.** Median estimated time per notexin fibroblast mouse, each mouse projected individually, with centring on the input-object mean (v3) or on the mean of uninjured cells.

**Proposed modification.** Express both the trajectory and the cells relative to the uninjured state (trajectory at t = 0; mean of uninjured cells). With this change, uninjured mice are assigned 0 h and estimates are independent of the composition of the input object.

### Gene selection on the input object

**Implementation**: 

```python
mean_expr = E.mean(axis=0)
keep      = mean_expr > expr_threshold
cv        = var_expr / (mean_expr + 1e-10)     # variance-to-mean ratio
keep      = keep & (cv > cv_threshold)
```

**Rationale.** Genes are selected on the input object, so the projection space differs between datasets, and notexin and VML cells are projected onto different axes.

**Result.** Of the genes passing both thresholds, 55 are shared between notexin and VML fibroblasts; 122 pass only in notexin and 30 only in VML. Estimates for the same VML samples differ by up to 175 h between the two selections (Figure 3).

<img width="750" height="425" alt="04_issue2_gene_selection" src="https://github.com/user-attachments/assets/5ad65998-fa4d-4bc2-8431-a2d2d04a1909" />

**Figure 3.** Median estimated time for each VML fibroblast sample with genes selected on the VML scRNA-seq dataset (v3) or on the notexin scRNA-seq dataset.

**Proposed modification.** Select genes once on the notexin reference and apply the same set to all datasets.

### Dissociation-associated genes

**Implementation**: All reference-trajectory genes detected in the cells are used, including 24 dissociation-associated genes (e.g. *Fos*, *Jun*, *Egr1*, *Atf3*, *Hspa1a*).

```python
genes = F_df.columns.to_numpy()                       # all 3,327 trajectory genes
common_genes = np.intersect1d(genes, raw_gene_names)
```

**Rationale.** In tissue, these genes are induced within hours of injury. In scRNA-seq data they are also induced by enzymatic dissociation in injured and uninjured cells (Machado et al. 2021).

**Result.** In notexin fibroblasts, the mean expression of these genes does not change across collection times (Figure 4). Among uninjured cells, distance from the uninjured state correlates with dissociation-gene expression (Spearman ρ = −0.55); the correlation is reduced to −0.13 when these genes are excluded.

<img width="750" height="425" alt="05_issue3_stress_genes" src="https://github.com/user-attachments/assets/70565e0c-1165-4ec5-832a-3ce0d29314b3" />

**Figure 4.** Mean log fold change of 24 dissociation-associated genes relative to uninjured mice, per notexin fibroblast mouse.

**Proposed modification.** Exclude some set of dissociation-associated, ribosomal and mitochondrial genes from the reference, or at least keep their expression profiles in mind as it might be challenging to disentangle real biological signal from experimental confounds. 

### Regression of genes detected per cell

**Implementation**:

```python
if correct_covariate and covariate_col in adata.obs.columns:
    cov = adata.obs[covariate_col].values.astype(float)
    cell_pcs = _regress_covariates(cell_pcs, cov.reshape(-1, 1))
```

**Rationale.** The number of genes detected per cell is commonly treated as a technical covariate. In this dataset it also varies with injury: the median is 1,841 in fibroblasts at day 0 and 4,600 at day 1.

**Result.** With regression, 48% of day-1 and 32% of day-2 fibroblasts are classified as regenerating; without regression, 93% and 84% (Figure 5).

<img width="750" height="425" alt="06_issue4_genes_detected" src="https://github.com/user-attachments/assets/be5b8241-5ae0-4d26-991a-be566072490e" />

**Figure 5.** Fraction of notexin fibroblasts classified as regenerating at each collection time, with and without regression of `nFeature_RNA`.

**Proposed modification.** Omit the regression. If a depth adjustment is required, estimate it within mice.

### Classification threshold on distance from the uninjured state

**Implementation**:

```python
activation_raw = np.linalg.norm(cell_pcs - t0_pc, axis=1)    # distance from the uninjured state
gmm = GaussianMixture(n_components=2, random_state=42)       # resting vs regenerating
is_regen = gmm_labels == regen_c
hours_all[is_regen] = np.exp(t_star[is_regen]) - 1           # times assigned to regenerating cells only
```

**Rationale.** Along the reference trajectory, distance from the uninjured state increases and then decreases as tissue recovers. A single threshold on this distance may not distinguish uninjured cells from early or late regenerating cells.

**Result.** The threshold retains trajectory positions between 85 and 219 h (Figure 6). Cells positioned on the trajectory before 85 h or after 219 h are classified as resting.

<img width="750" height="425" alt="07_issue5_resting_filter" src="https://github.com/user-attachments/assets/2b24e861-7743-497c-b9a1-75d2a09673be" />

**Figure 6.** Normalized distance from the uninjured state along the reference trajectory, with the v3 threshold. Shaded regions are below the threshold.

**Proposed modification.** Remove the classification step and compute a posterior distribution over time for every sample.

### Residual

**Implementation**: The residual is the distance to the trajectory in the two-PC space.

```python
residual_norm = sq_dist_min / (activation_raw ** 2 + 1e-10)
```

**Rationale.** Approximately 15% of each cell's variance lies in the two-PC space. Variation outside this space, where additional transcriptional programs would appear, does not contribute to the residual.

**Result.** A synthetic program was added to half of the day-5 notexin fibroblasts. In 30-cell pseudobulks, the two-PC residual does not distinguish modified from unmodified profiles (AUC 0.49); a residual computed across all trajectory genes separates them completely (AUC 1.00; Figure 7).

<img width="750" height="425" alt="08_issue6_residual" src="https://github.com/user-attachments/assets/070b6a62-2cd7-44ad-9290-e1304b9fc476" />

**Figure 7.** Residuals of 30-cell pseudobulks of day-5 notexin fibroblasts with and without a synthetic gene program. (a) Residual in the two-PC space (v3). (b) Residual across all trajectory genes.

**Proposed modification.** Compute the residual across all reference genes and compare it with notexin samples at the same estimated time.

### Trajectory range beyond the notexin timepoints

**Implementation**:  The trajectory grid extends to 336 h, and cells collected before day 15 are retained.

```python
times = fit_df["timepoint_log"].to_numpy()     # trajectory grid: 0-336 h
adata = adata[adata.obs['Time.Point'] < 15]    # retains VML day 14
```

**Rationale.** The notexin scRNA-seq dataset covers days 0–7, so the 168–336 h segment of the trajectory cannot be validated against muscle cells of known age.

**Result.** v3 assigns 33% of uninjured notexin fibroblasts to times beyond 168 h (Figure 9). In the VML scRNA-seq dataset, 18–38% of cells from day 14 onward are assigned to the 336 h boundary.

<img width="750" height="425" alt="10_issue8_untested_range" src="https://github.com/user-attachments/assets/d806be1e-3d95-4e4c-96af-6240fa707ece" />

**Figure 9.** Fraction of notexin fibroblasts assigned to trajectory times beyond 168 h by v3, by collection time.

**Proposed modification.** Restrict estimation to 0–168 h and report later samples as outside the validated range.

## Code availability

| Notebook | Contents |
| --- | --- |
| `New_Work_AG_9_24_26/cellprojection-review/CellProjectionReview.ipynb` | Component-level evaluation of v3 (Sections 4–5) and initial notexin-reference analyses |
| `New_Work_AG_9_24_26/cellprojection-v4/CellProjection-v4.ipynb` | v4: data harmonisation, reference construction, validation, multi-organ comparison and VML application (Sections 3, 6–7) |
| `New_Work_AG_9_24_26/presentation/PresentationFigures.ipynb` | Figures 1–19 |

All notebooks use the `cellprojection-review` conda environment (`environment.yml` in each analysis folder).

## References

- De Micheli AJ et al. (2020) Single-cell analysis of the muscle stem cell hierarchy identifies heterotypic communication signals involved in skeletal muscle regeneration. *Cell Reports* 30:3583–3595. [doi:10.1016/j.celrep.2020.02.067](https://doi.org/10.1016/j.celrep.2020.02.067)
- Larouche JA et al. (2022) Neutrophil and natural killer cell imbalances prevent muscle stem cell–mediated regeneration following murine volumetric muscle loss. *PNAS* 119:e2111445119. [doi:10.1073/pnas.2111445119](https://doi.org/10.1073/pnas.2111445119)
- Machado L et al. (2021) *Cell Stem Cell* (dissociation-induced stress response in muscle stem cells).
- McKellar DW et al. (2021) Large-scale integration of single-cell transcriptomic data captures transitional progenitor states in mouse skeletal muscle regeneration. *Communications Biology*. [Link](https://www.nature.com/articles/s42003-021-02810-x)
- Walter LD et al. (2024) Transcriptomic analysis of skeletal muscle regeneration across mouse lifespan identifies altered stem cell states. *Nature Aging*. [doi:10.1038/s43587-024-00756-3](https://www.nature.com/articles/s43587-024-00756-3)
- GEO series GSE143437, GSE162172, GSE232106, GSE163376.


