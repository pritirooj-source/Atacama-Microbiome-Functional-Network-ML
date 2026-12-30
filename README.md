# Functional Prediction, Co-occurrence Networks, and Machine Learning on Atacama Soil Microbiome

In this project, I extended my 16S rRNA amplicon analysis of hyper-arid Atacama Desert soils using **PICRUSt2** and the **R `microeco` framework** to investigate community metabolic functions, inter-taxa network associations, and machine-learning-based biomarker discovery across `Baquedano` and `Yungay` transects.

---

## 📁 What's Inside

* **`images/`** — Seven 300 DPI publication-grade figures covering MetaCyc pathway LEfSe, taxonomic biomarkers, shared/unique ASV Venn diagram, co-occurrence hub network, Phylum-level network chord diagram, Random Forest ROC-AUC curve, and top biomarker genera.
* **`results/`** — Predicted MetaCyc pathway abundance table with descriptions (`path_abun_unstrat_descrip.tsv.gz`) and network topology metrics (`network_topology_stats.csv`).
* **`scripts/`** — Reproducible R scripts (`part1_func_and_lefse.R`, `part2_venn_network_ml.R`, `fix_plots_tutorial.R`) and full workflow documentation (`PICRUSt2_Microeco_Workflow_Guide.md`).

---

## 🔬 Step-by-Step Workflow & Results

### 1. Metabolic Pathway Prediction (`PICRUSt2 v2.5.2`)
* Predicted Enzyme Commission (**EC**), KEGG Ortholog (**KO**), and **MetaCyc** pathway abundances from denoised ASV sequences using `picrust2_pipeline.py` (**987 of 989 ASVs** retained below `NSTI ≤ 2.0`) and mapped functional descriptions via `add_descriptions.py`.
* Identified **153 significantly differential MetaCyc pathways** between `Baquedano` and `Yungay` soils using **LEfSe** (`trans_diff`).

![PICRUSt2 MetaCyc Pathways](images/01_picrust2_pathway_lefse.jpg)

### 2. Taxonomic Biomarkers & Shared Community (`microeco`)
* Imported QIIME 2 artifacts (`.qza`) directly into R via `qiime2meco()`, unified taxonomy (`tidy_taxonomy`), and filtered mitochondrial/chloroplast reads.
* Detected **73 differentially abundant bacterial taxa** across transects (`LEfSe`) and quantified shared vs. transect-specific ASVs using a sequence-weighted **Venn diagram** (`trans_venn`).

![Taxonomic LEfSe Biomarkers](images/02_taxa_lefse_biomarkers.jpg)
![Shared and Unique ASVs Venn Diagram](images/03_venn_diagram.jpg)

### 3. Microbial Co-occurrence Network & Phylum Chord Diagram (`trans_network`)
* Constructed a Spearman correlation-based co-occurrence network (`|r| ≥ 0.6, p < 0.05`) and partitioned ecological modules using `cluster_fast_greedy` (**11 distinct modules** identified).
* Visualized the hub-degree co-occurrence network colored by Phylum alongside a circular **Chord diagram** (`circlize`) summarizing cross-phylum positive associations.

![Co-occurrence Interaction Network](images/04b_spider_web_network.jpg)
![Phylum Network Chord Diagram](images/04a_phylum_network_chord.jpg)

### 4. Machine Learning Biomarker Discovery (`Random Forest`)
* Trained a **Random Forest** classifier (`trans_classifier`, 70/30 train-test split) on Genus-level relative abundances across **134 bacterial features** to predict soil transect origin.
* Achieved an **ROC-AUC of 0.83** across both transects on the held-out test set and ranked the top 15 predictive biomarker genera (`MeanDecreaseGini`), including *Ralstonia*, *Gaiella*, and *Rubrobacter*.

![Random Forest ROC-AUC Curve](images/05_ml_random_forest_roc.jpg)
![Top 15 Machine Learning Biomarkers](images/06_ml_top_biomarkers.jpg)

---

## 🛠️ Software & Environment
* **OS:** WSL2 (Ubuntu 22.04 LTS)
* **Functional Inference:** PICRUSt2 (`v2.5.2`), HMMER, EPA-ng, GAPPA, MinPath
* **Statistical & ML Suite (R v4.3):** `microeco`, `file2meco`, `igraph`, `circlize`, `randomForest`, `caret`, `ggplot2`
