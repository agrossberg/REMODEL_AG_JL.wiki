Primary question: Is there a shared, cross-organ program of tissue response to acute injury, or does each organ respond differently?

Things to explore:

* Shared vs. organ-specific: Which transcriptional programs are induced after injury in all seven organs, and which are found in only one or a few?
* Timing: Do the shared programs, follow the same timing in every organ, or do some organs activate or resolve them earlier or later? Do injury programs eventually return back to baseline uninjured state, or do they persist, as in fibrosis or a failure to regenerate?
* Spatial localization: Are these programs concentrated at the injury site and organized spatially, for example by distance from the lesion edge? Which cell types are involved? Are the transcriptomic changes primarily driven by transcriptional changes in specific cells or by changes in the number or type of cells at the injury site? 
* Mode of injury: Do shared programs differ between ischemic, toxic and mechanical injury?
* Acute vs. chronic injury: Do shared programs differ between acute and chronic injury settings? 

| Organ | Injury model | Spatial study (folder) | Timepoints (slices) | Uninjured baseline | Spot-level injury-site annotation | Single-cell reference (folder / file) |
|----|----|----|----|----|----|----|
| Heart | Myocardial infarction | calcagno-heart | 0 (2), 1h, 4h, 3d (3), 7d (3) | Sham, same study | None in merged object; border-zone mapping in source folder (BZ_spatial_integration_mapping.R, Spatial_object_integrated@meta.data.csv) | farbehi-heart/farbehi-heart-sc.RDS (MI vs sham, d3/d7) |
|  |  | jung-heart | 1d, 3d, 7d | None | None |  |
|  |  | yamada-heart | 0, 1d (3), 7d (3), 14d (3) | Sham, same study | None |  |
| Brain | Cortical ischemia (stroke) | han-brain\* | 0 (4), 2d (4) | Sham, same study | None | zheng-brain/zheng-brain-sc.RDS |
|  |  | scott-brain | 0, 2d, 10d, 21d | Sham, same study | None |  |
|  |  | zucha-brain\* | 0, 1d, 3d, 7d (2) | Sham, same study | None |  |
| Kidney | Ischemia–reperfusion | dixon-kidney | 0, 4h, 12h, 2d, 42d | Sham, same study | None | kirita-kidney/ (GSE139107 raw files: control, 4h, 12h, 2d, 14d, 6wk; not yet assembled) |
|  |  | michael-kidney | 0, 6h | Sham, same study | None |  |
| Liver | Acetaminophen (APAP) overdose | ben-mosche-liver | 1d (2), 2d (2), 3d (2) | None | Lobular zone 1–3 (zone). APAP necrosis is pericentral (zone 3), so zone is a usable proxy. | ben-mosche-liver/ben-mosche-liver-sc.RDS (APAP) |
|  |  | matchett-liver | 0 (3), 1d (2), 1.5d (2), 2d (4) | Non-injured, same study | None |  |
|  | Healthy only | guilliams-liver | 0 (4) | Baseline only | n/a |  |
| Lung | Bleomycin | franzen-lung | 0 (6), 7d (9), 21d (9) | Time-matched controls at d7/d21, labelled 0h | None (animal IDs available in animal) | strunz-lung/strunz-lung-sc.RDS (bleomycin, GSE141259) |
| Muscle | Volumetric muscle loss (2 mm) | larouche-muscle | 7d (4), 14d (2) | None in same study | Defect / Transition / Intact (Zone, comp) | larouche-muscle/cellbender_vml_and_notexin.RDS (VML + notexin, ambient-RNA corrected) |
|  | Uninjured only | heezen-muscle | 0 (2) | Baseline only (different study and strain) | n/a |  |
| Skin | Excisional wound (slides say "stented") | foster-skin | 0, 2d, 7d, 14d | Uninjured, same study | None | yang-skin/yang-skin-sc.RDS (wound d7/14/21); guerrero-juarez-skin/rawdata (not yet assembled) |
|  |  | konieczny-skin | 0, 3d (2) | Uninjured, same study | None |  |

- Replication across studies is possible for heart (3 studies), brain (3), liver (2 injured), kidney (2) and skin (2). These organs can separate organ effects from study effects. Lung and muscle are single-study.

- Use raw counts, not the processed objects. Each study-vis.RDS stores raw counts. Export counts, spot coordinates and metadata. Then redo QC, normalization and everything downstream yourself.

| \# | Scientific question | Method | Python packages | Data input |
|----|----|----|----|----|
| 0 | What samples, conditions and timepoints actually exist? (foundation) | Build a sample sheet (GEO accession, study, organ, injury model, timepoint, sex, age, animal, etc). Check against original data in GEO. | pandas | currmeta.RDS (spot metadata: study, tissue, timepoint, replicate, injured, x, y); GEO records |
| 1 | What changes after injury in each organ? (organ-specific responses) | Sum raw counts per slice (pseudobulk). Test injured vs same-study baseline with study as a covariate. Where n = 1 per timepoint, model time as a trend, not as separate groups. | decoupler (pseudobulk), pydeseq2, statsmodels | Raw counts (RNA assay) from each study-vis.RDS; baselines as in Table 1 |
| 2 | Which programs are shared across organs, and which are organ-specific? | MOFA+ with groups = organs: each factor is either active in all organs (shared) or in a subset (specific). Alternative: consensus NMF per organ, then match programs across organs by gene-loading correlation. Test robustness by leaving one study out at a time. | mofapy2, cnmf, scanpy | All 16 studies; within-organ replication from heart, brain, liver, kidney, skin |
| 3 | What biology does each program represent? | Pathway and TF activity scoring (PROGENy, CollecTRI, MSigDB Hallmark), with all tested genes as the background set | decoupler | Program gene loadings from Q2 |
| 4 | When does each program peak and resolve in each organ, and where does timing diverge? | Per-organ program trajectories with uncertainty (bootstrap over slices); estimate peak time. MEFISTO for smooth factors and timeline alignment across organs. Treat cross-organ timing as exploratory. | mofapy2 (MEFISTO), statsmodels | Organs with ≥3 timepoints |
| 5 | Are injury programs localized at the injury site? | Score programs on spots; spatial autocorrelation (Moran's I); hotspot detection (Getis–Ord); program score vs distance from the lesion edge. Compare against ground-truth annotations. | squidpy, esda (PySAL), spatialdata / spatialdata-io | Spot coordinates (x, y); H&E images and scalefactors (in source folders for some studies, otherwise GEO). |
| 6 | Which cell types carry each program (optional)? | Estimate cell-type composition of each spot with organ-matched scRNA references; relate program scores to cell-type abundance. | cell2location (scvi-tools) | Single-cell references in Table 1 |
| 7 | Are results driven by study or batch? | scVI integration with batch; check that clusters and factors mix across studies within an organ. | scvi-tools (or harmonypy) | Same raw counts as Q1 |