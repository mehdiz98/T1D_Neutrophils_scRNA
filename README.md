# T1D neutrophils: whole-blood single-cell RNA-seq (BD Rhapsody)

Analysis notebooks for the neutrophil project of the KU Leuven diabetes lab: whole blood from children and adults
who are Healthy, in **Stage 1** (islet autoantibodies, before symptoms) or in **Stage 3** (clinical type 1 diabetes),
sequenced with BD Rhapsody whole-transcriptome chemistry. The aim is to describe neutrophil states in blood and to see
how they differ with age and with disease stage.

**Status, 17 December 2026:** every analysis on the lab's list has run once on the round-2 data (23 donors).
This repository holds the latest version of each notebook, with its outputs. The data are not included.

## Samples and the two rounds

- **24 samples**: 12 children and 12 adults. Groups in round 2: children 4 Healthy, 4 Stage 1, 3 Stage 3; adults
  4 / 4 / 4.
- **Round 1** (October–November): all 24 donors. Results in `processed_v2/`.
- **Round 2** (from 25 November; notebooks marked `_v3`): 23 donors. NO_Kid_1 was removed (unwell at sampling, DKA
  nine days before), and 367 technical genes are masked (mitochondrial, ribosomal and the 314 genes that mark the old
  chemistry). Everything from integration (07) on was re-run. Results in `processed_v3/`.
- **Old chemistry:** SBI003, SBI004 and SBI005 were run with BD WTA v1 beads, all other samples with WTA v2. They are
  kept, and every comparison is also checked without them.
- Steps 01–06 work one sample at a time, so their round-1 outputs were reused in round 2.

## Notebooks

All notebooks are in `notebooks/`, in the order they run.

### Preprocessing, per sample (01–06; round 1, reused in round 2)

| Notebook | What it does |
|---|---|
| `01_load_unfiltered_BD` | Reads BD's unfiltered matrices of all 24 samples and puts them on one gene list; one file per sample. |
| `02_barcode_rank_diagnostics` | Finds, per sample, the valley between empty wells and cells (the cell cutoff) and where neutrophils sit on the count axis. |
| `03a_export_for_emptydrops` | Exports each sample's unfiltered counts for R. |
| `03b_emptydrops` (R) | Runs emptyDrops with the valley as `retain`; used to check the barcodes just below the cutoff. |
| `04_cells_and_rescued_check` | Cells = barcodes above the valley. Shows that the barcodes emptyDrops would rescue look like fragments, not missed neutrophils. |
| `05a_lineage_aware_qc` | First-pass lineages and QC flags per lineage, so that neutrophils (few molecules, little mitochondrial RNA) are not removed by one cutoff. |
| `05b_scdblfinder` (R) | Doublet calls with scDblFinder, using the lineages as clusters. |
| `05c_apply_qc` | Keeps QC-passed singlets and removes clusters that are mostly doublets (neutrophil + T-cell mixes). |
| `06a_soupx_export` | Exports kept cells, clusters and the ambient ("soup") profile for SoupX. |
| `06b_soupx` (R) | Ambient RNA correction with SoupX. |
| `06c_soup_check` | Checks the SoupX model per cell; builds an own-cells soup profile for SBI003–005, whose empty wells do not match their cells. |
| `06d_soupx_combine` | Combines the corrected counts of all samples for integration. |

### Integration, annotation and the neutrophil object (round 2)

| Notebook | What it does |
|---|---|
| `07_integration_v3` | Integrates the 873,835 cells of the 23 donors. Harmony scored best overall (0.847; scVI 0.785). Clustering and a new check of the old-chemistry samples. |
| `08_annotation_v3` | Annotates all cells: 96.0% keep their round-1 cell type and 98.8% their lineage. Lists the 314 genes that separate the old-chemistry donors. |
| `08b_marker_heatmap` | Marker heatmaps of every cell type, to check the annotation (round 1). |
| `09_neutrophil_subset_v3` | Writes the 509,376 clean neutrophils with raw and SoupX counts and marks the 367 technical genes. Input of every later step. |

### UnPaSt biclustering (10a–10d)

| Notebook | What it does |
|---|---|
| `10a_unpast_pilot` | Round 1. UnPaSt per donor on two pilot donors: WGCNA against three Leiden/ARI settings (time, memory, agreement). |
| `10b_unpast_all_donors` | Round 1. UnPaSt per donor (WGCNA) for all 24 donors. |
| `10c_unpast_programs` | Round 1. Puts the per-donor programmes on all neutrophils and tests them between Healthy, Stage 1 and Stage 3 (run A, all 24 donors). |
| `10d_unpast_pooled_v3` | Round 2. UnPaSt once on all 509,376 neutrophils pooled (the design of the PSC project), technical genes removed. Only an interferon bicluster differs between groups (Stage 1), and one donor, AR_Kid_2, gives 46% of its Stage 1 members. |

10a, 10b and 10d clone UnPaSt themselves (`ozolotareva/unpast_paper`, branch `memory-optimization`, commit `b81c9f2`)
into `tools/unpast_paper/`, and write their own helper code from the notebook.

### Neutrophil states (11a–11e; round 2)

| Notebook | What it does |
|---|---|
| `11a_reference_panel_v3` | Collects neutrophil states from published studies and keeps the genes that work in our blood, in 14 themes. Used to name and check states, not to define them. |
| `11b_subtyping_input_v3` | Removes the last doublets and chooses the genes and the embedding (Harmony, 2,000 genes). |
| `11c_programmes_v3` | Consensus NMF: 16 gene programmes, 7 of them neutrophil states; the rest are technical or RNA of other cells. |
| `11d_states_v3_strict_relaxed` | Turns programmes into states, in a strict version (needs a density gap; only S05 separates) and a relaxed version (5 states, used from here on). |
| `11e_markers_v3` | Five core marker genes per separate state (AUROC per donor, checked across cohorts) and a scoring function for other cohorts. |

The five relaxed states:

| State | Share of neutrophils | Notes |
|---|---|---|
| S01 continuum | 72.2% | mature, granule-high |
| S02 IFN type I | 11.5% | core markers MX1, IFIT3, IFI6, IFIT2, IFIT1 |
| S03 NF-κB / chemokine | 8.2% | the least stable state |
| S04 IFN type I + IFN-γ | 7.9% | GBP genes, STAT1, CD274 |
| S05 immature granulocytes | 0.1% (537 cells) | core markers BPI, EMB, CPNE3, S100A8, PGLYRP1; the only separate state |

### Comparisons for the lab (12a–12f; round 2)

Three questions: age (adults vs children), disease (Stage 1 and Stage 3 vs Healthy, Stage 3 vs Stage 1) and age × Stage.
Each donor counts once (pseudobulk or donor-level shares), with genetic sex as covariate. A result is called robust
only if it reaches FDR 0.05 and holds when each donor is left out, without the old-chemistry donors, and with the
sample series or the handling score as covariate.

| Notebook | What it does |
|---|---|
| `12a_age_stage_comparisons_v3_rev2` | Blood composition, cell counts, genes, signatures and gene sets of the whole neutrophil compartment. |
| `12b_state_comparisons_v3` | The same comparisons within each neutrophil state. |
| `12c_differential_abundance_v3` | Tests neighbourhoods of the neutrophil map (Milo approach), for shifts that state labels would hide. |
| `12d_cell_communication_v3` | Ligand–receptor interactions between neutrophils and 15 other cell types (LIANA consensus). |
| `12e_pseudotime_v3` | A maturation score axis, each donor's place on it and genes whose trajectory differs between groups. |
| `12f_summary_for_conny_v3` | Sorts every robust result into the three questions, adds the top genes and pathways of each state. |

**Main results so far** (first findings; 3–4 donors per cohort and group):

- **NK cells** are lower in Stage 1 (×0.33 of Healthy, as share of lymphocytes) and in Stage 3 (×0.48), robust in
  children and adults. This is the clearest Stage result.
- **Age** changes about 300 neutrophil genes (172 up, 126 down in adults), mostly the same genes in every state.
  **Stage** changes almost none: one gene (TRDMT1) in Stage 1, none in Stage 3 vs Healthy.
- The **Stage 1 interferon** rise (S02 and S04 regions) comes mostly from two donors, AR_Kid_2 and AR_Adult_1.
- **S05 immature granulocytes** are most frequent in Stage 3 (median 3.8 per 1,000 neutrophils in children, 1.3 in
  adults, against 0.3–0.5 in the other groups); too few cells per donor for a test.
- No group sits at a different place along maturation, and cell–cell communication changes with Stage only through
  the lower NK share.

## How to run

- Project folder `~/KULeuven` on the analysis server (set as `PROJECT_DIR` at the top of each notebook). Raw BD output in
  `data/Kids/` and `data/Adults/`.
- Conda environment **`t1d_neutro`**: Python kernel, and the **R (t1d_neutro)** kernel for `03b`, `05b` and `06b`.
- Run in number order. 01–06 run once per sample; 10a–10c read the round-1 objects in `processed_v2/`; all `_v3`
  notebooks read and write `processed_v3/`.
- Long steps (UnPaSt, WGCNA) run as detached jobs; re-running a notebook skips the jobs that already finished.

## Next steps

1. Discuss the 12f summary with the lab and choose which results to follow up.
2. **10e:** compare UnPaSt settings (per donor or pooled, WGCNA or Leiden/ARI) on criteria fixed before any Stage
   result is looked at.
3. **Follow-up notebooks** (numbers not fixed yet): look at the main findings donor by donor:
   - the NK drop (12a);
   - the Stage 1 interferon regions (12c) and the two interferon donors, AR_Kid_2 and AR_Adult_1: what they share
     clinically (infection, vaccination) and whether their signal is type I or IFN-γ;
   - the immature state S05 in Stage 3.
4. **External checks:** GSE110914 (bulk RNA of purified blood neutrophils; Vecchio et al. 2018), Codazzi et al. 2025
   (new-onset children with and without DKA), INNODIA (Suomi et al. 2026), the T1D interferon signature of Vecchio et
   al. 2018 and the type II interferon neutrophil subset of Nishide et al. 2025. Apply the 11e scoring function to
   these cohorts.
5. **With HLA typing:** test the HLA genes with genotype as covariate (reads of HLA genes follow each donor's alleles,
   so HLA findings are set aside until then).
6. Optional: count the neutrophils among the 25,783 cells that our cell calling adds to BD's.

## Notes

- `figures/` holds the figures of the preprocessing notebooks 02–06 from the first upload (6 November); they still
  apply, because 01–06 were not re-run.
- The notebooks keep their outputs (figures and tables). Some outputs show the donor table (codes, group, sex, age),
  so keep this repository **private**.
- Only the latest version of each notebook is here. Earlier versions (round-1 07–09 and 10d, the NeuMap 11a, the first
  11d and 12a runs) and the scratch notebooks stay on the server.
- File names lost their download suffixes (`-2`, `-3`, …): for example, `05c_apply_qc-3.ipynb` on the server is
  `05c_apply_qc.ipynb` here.
