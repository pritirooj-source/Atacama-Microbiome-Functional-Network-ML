# Reproducible Workflow Guide: PICRUSt2 Functional Prediction & R `microeco` Pipeline

**Purpose:** End-to-end reproducible workflow to export denoised QIIME 2 artifacts (`.qza`), predict metagenomic functions (EC, KO, MetaCyc pathways) using **PICRUSt2**, and generate publication-grade statistical, network, and Machine Learning figures using **R (`microeco`)**.

---

## Step 1: Export QIIME 2 Artifacts (`qiime2-amplicon`)
```bash
conda activate qiime2-amplicon
mkdir -p functional_and_r_analysis/picrust2_work
cd functional_and_r_analysis/picrust2_work

qiime tools export --input-path ../../asv-seqs-ms2.qza --output-path exported_input
qiime tools export --input-path ../../asv-table-ms2.qza --output-path exported_input
```

## Step 2: Metabolic Pathway Prediction (`PICRUSt2 v2.5.2`)
```bash
conda activate picrust2

picrust2_pipeline.py \
  -s exported_input/dna-sequences.fasta \
  -i exported_input/feature-table.biom \
  -o picrust2_out \
  -p 2 \
  --verbose

add_descriptions.py -i picrust2_out/pathways_out/path_abun_unstrat.tsv.gz -m METACYC \
  -o picrust2_out/pathways_out/path_abun_unstrat_descrip.tsv.gz
add_descriptions.py -i picrust2_out/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz -m EC \
  -o picrust2_out/EC_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz
add_descriptions.py -i picrust2_out/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz -m KO \
  -o picrust2_out/KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz

zcat picrust2_out/pathways_out/path_abun_unstrat.tsv.gz > path_abun_unstrat.tsv
cd ..
```

## Step 3: R `microeco` Statistical, Network & Machine Learning Pipeline
- **`part1_func_and_lefse.R`:** Imports `.qza` artifacts via `qiime2meco()`, cleans taxonomy, and runs LEfSe differential analysis on MetaCyc pathways and bacterial taxa.
- **`part2_venn_network_ml.R`:** Computes sequence-weighted Venn diagrams (`trans_venn`), network topology metrics (`trans_network`), and Random Forest classification (`trans_classifier`, ROC-AUC & feature importance).
- **`fix_plots_tutorial.R`:** Generates publication-grade Phylum Chord diagrams (`circlize`) and hub-degree co-occurrence network graphs.
