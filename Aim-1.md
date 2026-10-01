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


# Evaluation approach 

- **Test data.** Notexin fibroblasts (`walter_fib_all.h5ad`; 38,754 cells, 65 mice), the dataset used for the preliminary results on the project slides.
- **Design.** Each analysis changes a single step of v3 and holds all other steps constant.
- **Metric.** Mean absolute difference between each mouse's median estimated time and its collection time, over injured mice. Mice, not cells, are treated as independent units.
- **Validation of v4.** Leave-one-mouse-out (each mouse is estimated with a model fitted without it) and leave-one-study-out (all mice from one GEO series are withheld).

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

**Figure 6.** Normalised distance from the uninjured state along the reference trajectory, with the v3 threshold. Shaded regions are below the threshold.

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

### Projection of individual cells

**Implementation**: Each cell is projected independently.

```python
E = raw_X[:, cell_idx].toarray().astype(float)   # one row per cell
best_idx = sq_dists.argmin(axis=1)               # nearest trajectory point per cell
```

**Rationale.** Within a mouse, cells are dispersed in PC space over a range comparable to the full trajectory. The trajectory also changes more slowly after the first days, so a given dispersion corresponds to larger time intervals: ±10 h at day 1, ±27 h at day 3.5 and ±95 h at day 7.

**Result.** Profiles simulated on the trajectory with the measured single-cell variance are recovered accurately to day 3.5; beyond this, single-cell estimates are biased toward earlier times (300 h is recovered as 250 h). Thirty-cell pseudobulks are recovered accurately at all times (Figure 8).

<img width="750" height="425" alt="09_issue7_single_cell_noise" src="https://github.com/user-attachments/assets/3b6ad3d5-a94c-479b-8726-4b2f1a6033b2" />

**Figure 8.** Estimated versus simulated time for profiles placed on the reference trajectory with measured single-cell noise, for single cells and 30-cell pseudobulks (median and interquartile range).

**Proposed modification.** Estimate time for pseudobulks (per mouse) or metacells of approximately 30 cells.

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

### Combined effect within v3

Modifications 4.1, 4.3, 4.4 and 4.5 together reduce the MAE from 41 h to 29 h (Figure 10). Estimates after day 3 remain later than collection times, consistent with the difference between the reference (multi-organ spatial pseudobulk) and the projected data (single cells from one tissue).

<img width="750" height="425" alt="11_v3_fixes_scorecard" src="https://github.com/user-attachments/assets/73403617-1db1-4f90-a427-7624a9597e3b" />

**Figure 10.** MAE per notexin fibroblast mouse for v3 and for v3 with modifications 4.1, 4.3, 4.4 and 4.5.

---

## Additional analyses

### Joint projection of notexin and VML cells

The export in cell 7 of the saved v3 run (`dc_both.csv`, 8,628 cells) corresponds to `dc_both.h5ad` after the `Time.Point < 15` filter. Notexin and VML dendritic cells were therefore projected jointly, and gene selection, centring and the classification threshold were derived from the combined object.

In the combined fibroblast object, notexin cells constitute 93% of the total. Projected alone, VML day-7 3 mm fibroblasts are estimated 6 h later than 2 mm fibroblasts; projected jointly with notexin cells, 78 h earlier (Figure 11). Notexin estimates change by approximately 3 h.

<img width="750" height="425" alt="12_pooling_changes_answer" src="https://github.com/user-attachments/assets/bfad4b5a-32a2-41c7-a198-4cb3f0908751" />

**Figure 11.** Difference in median estimated time between VML day-7 3 mm and 2 mm fibroblasts, with VML projected alone or jointly with notexin cells.

**Proposed modification.** Derive all parameters from the notexin reference only and project VML samples against the fixed reference with a VML-specific baseline.

### Dendritic cells

v3 median estimates for notexin dendritic cells range from 63 to 110 h across collection times of 0–168 h (Figure 12).

<img width="750" height="425" alt="13_v3_dendritic_cells" src="https://github.com/user-attachments/assets/9449862c-acf4-4d20-badc-b3fd60db1116" />

**Figure 12.** Median v3 estimate per collection time for notexin dendritic cells.

### Muscle-only spatial reference

The muscle samples of the multi-organ Visium dataset cover three timepoints (0, 7 and 14 days), with the day-0 samples from a different study. Changes relative to uninjured are highly correlated between day 7 and day 14 (Pearson r = 0.91; Figure 13), so these samples do not resolve the two timepoints.

<img width="750" height="425" alt="14_visium_muscle_d7_vs_d14" src="https://github.com/user-attachments/assets/d16ba6b4-585a-450a-98d7-5dc2ca857262" />

**Figure 13.** Log fold change relative to uninjured for muscle Visium samples at day 7 versus day 14.

---

## Revised approach (v4)

v4 derives the reference from the notexin scRNA-seq dataset and estimates time per mouse or per 30-cell metacell. The implementation is in `New_Work_AG_9_24_26/cellprojection-v4/CellProjection-v4.ipynb`.

1. **Data harmonisation.** A single set of rules is applied to all objects: duplicate samples are identified from expression, metadata encodings are harmonised, and age, sequencing depth and sex are attached to each sample.
2. **Pseudobulk.** Expression is averaged per mouse within each cell type.
3. **Reference.** For each gene, a natural cubic spline in log(time + 1) with an age term is fitted to the notexin pseudobulks. Genes are retained if their time effect is significant in both single-study age groups (old mice, GSE162172; geriatric mice, GSE232106). Dissociation-associated, ribosomal and mitochondrial genes are excluded.
4. **Estimation.** Each sample is assigned a posterior distribution over 0–168 h; the 80% credible interval is calibrated on held-out notexin mice. Each sample also has a response size, the magnitude of its change relative to notexin (1 = notexin magnitude), so that time is inferred from which genes have changed as well as from the magnitude of change.
5. **Application to VML.** VML samples are projected onto the fixed notexin reference with a VML-specific baseline estimated from the VML uninjured sample and shrunk toward the notexin baseline.

Model, as implemented in the v4 notebook:

```python
# expression of gene g in sample s:  y = f_g(0) + offset_g + s * (f_g(t) - f_g(0))
# f_g: spline in log(hours + 1), fitted on notexin mice only
# offset_g: VML baseline shift (0 for notexin), shrunk toward 0
# s: response size, shrunk toward 1; t: time post-injury (0-168 h)
```

**Accuracy.** Under leave-one-mouse-out validation, the MAE for notexin fibroblasts is 13 h (v3: 41 h), and 81% of 80% credible intervals contain the collection time (Figure 14).

<img width="750" height="425" alt="16_v4_vs_v3_fibroblasts" src="https://github.com/user-attachments/assets/6b028dc3-4a17-4b8d-a2b6-e0c596fe2255" />

**Figure 14.** Estimated versus collection time per notexin fibroblast mouse. (a) v3. (b) v4, leave-one-mouse-out.

Accuracy is similar across cell types (Figure 15). Under leave-one-study-out validation, the MAE increases to 14–44 h.

<img width="750" height="425" alt="17_v4_all_cell_types" src="https://github.com/user-attachments/assets/8c72abf3-da48-4ddc-bc26-fa2d2f99ff0c" />

**Figure 15.** v4 MAE per mouse by cell type under leave-one-mouse-out and leave-one-study-out validation. The dashed line marks the v3 MAE for fibroblasts.

| Cell type | MAE, leave-one-mouse-out (h) | MAE, leave-one-study-out (h) |
| --- | --- | --- |
| Fibroblasts | 13 | 27 |
| Macrophages | 14 | 20 |
| Endothelial cells | 17 | 29 |
| Satellite cells | 14 | 23 |
| Dendritic cells | 15 | 22 |
| Myonuclei | 10 | 14 |
| T cells | 26 | 44 |

**Multi-organ reference trajectory.** When the multi-organ trajectory is used within the v4 framework, with each gene's scale fitted on notexin, the MAE for notexin fibroblasts is 15 h, equal to that of the notexin-derived trajectory on the same genes (Figure 16). Refitting the multi-organ trajectory without the six VML muscle samples does not change this result. The shape of the multi-organ trajectory therefore describes the temporal response of muscle fibroblasts, and it can serve as a reference within v4.

<img width="750" height="425" alt="18_cross_organ_calibrated" src="https://github.com/user-attachments/assets/a44149a1-0729-4451-bded-13e1215501b6" />

**Figure 16.** MAE per notexin fibroblast mouse for v3 and for v4 estimation with the multi-organ or notexin-derived trajectory, on the same genes.

---

## Application to the VML scRNA-seq dataset

**Response size.** Relative to their own uninjured sample, VML day-7 fibroblasts, endothelial cells and satellite cells have response sizes of 0.00–0.07, compared with approximately 1.0 for notexin day-7 mice (Figure 17; Table). Along the notexin trajectory, these samples remain close to the VML uninjured state, and their estimated times are near 0 h. VML macrophages have response sizes of 0.66 (2 mm) and 0.32 (3 mm).

<img width="750" height="425" alt="19_vml_response_size" src="https://github.com/user-attachments/assets/0fec3b95-1d4b-42e3-8648-60b14bb9d42f" />

**Figure 17.** Response size of VML day-7 samples by cell type. Grey bars, 10th–90th percentile of notexin day-7 mice (leave-one-mouse-out).

| Cell type | VML 2 mm | VML 3 mm | Notexin day 7 (median) |
| --- | --- | --- | --- |
| Fibroblasts | 0.02 | 0.00 | 1.01 |
| Macrophages | 0.66 | 0.32 | 0.90 |
| Endothelial cells | 0.00 | 0.00 | 0.98 |
| Satellite cells | 0.07 | 0.03 | 0.99 |
| Dendritic cells | 1.16 | 1.18 | 0.99 |

**Macrophage time estimates.** VML day-7 2 mm macrophages are estimated at 140 h (80% credible interval 64–168 h) and 3 mm macrophages at 40 h (1–90 h; Figure 18). The posterior probability that the 3 mm sample is earlier than the 2 mm sample is 0.78.

<img width="750" height="425" alt="20_vml_macrophages" src="https://github.com/user-attachments/assets/72692124-0b84-457c-9e49-8cd44293db10" />

**Figure 18.** Posterior distributions of estimated time for VML day-7 macrophages (2 mm and 3 mm). The dashed line marks the collection time.

**Off-trajectory residual.** Relative to notexin day-7 mice, the residual is 2.6-fold (2 mm) and 3.9-fold (3 mm) higher in VML fibroblasts, and 2.1-fold and 5.8-fold higher in VML macrophages (Figure 19). VML dendritic cells show residuals more than 20-fold higher, indicating that they differ substantially from notexin dendritic cells; their time estimates are therefore not informative.

<img width="750" height="425" alt="21_vml_unexplained_signal" src="https://github.com/user-attachments/assets/6c089a03-8134-4406-9298-039deddc41de" />

**Figure 19.** Off-trajectory residual of VML day-7 samples relative to the notexin day-7 median, by cell type.

### Limitations of the VML scRNA-seq dataset

- **One sample per defect size and timepoint**, each pooled from two mice. Inter-animal variation cannot be estimated, so 2 mm–3 mm differences cannot be tested statistically. The notexin scRNA-seq dataset contains 3–4 mice per age group and timepoint.
- **One uninjured sample.** The VML baseline is estimated from this single sample, so sample-specific effects propagate to all VML estimates. The second uninjured sample deposited on GEO (GSM5061892) would allow this to be assessed.
- **Notexin scRNA-seq data end at day 7.** VML samples from day 14 onward lie outside the validated range.
- **Different muscle, study and ambient-RNA correction.** VML samples are from quadriceps and were processed with CellBender; notexin samples are from tibialis anterior and were processed with SoupX. Without samples processed by both pipelines, a reduced biological response cannot be distinguished from a technical difference.

---

## Open items

| Item | Status | Requirement |
| --- | --- | --- |
| Additional VML mice per condition | Requires data | New samples, preferably processed alongside notexin samples |
| GEO samples absent from the objects (GSM5061892, GSM4977802) | Requires data | Download, processing and annotation |
| Reference beyond day 7 | Requires data | Regenerating scRNA-seq data after day 7 (e.g. public notexin datasets to day 21) |
| Genes contributing to the VML off-trajectory residual | Feasible with current data | Gene-level residuals in VML fibroblasts and macrophages |
| Within-mouse variation in progression | Feasible with current data | Dispersion of metacell estimates within mice compared with the dispersion expected from sampling noise |
| Cell-type composition over time | Feasible with current data | A second reference based on cell-type proportions per mouse |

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


