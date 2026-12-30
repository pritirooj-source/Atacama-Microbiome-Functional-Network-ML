library(microeco)
library(file2meco)
library(magrittr)
library(ggplot2)
theme_set(theme_bw())
set.seed(123)

# A. Chapter 10.2: Import QIIME 2 artifacts into microtable
mt <- qiime2meco(
  feature_table = "../asv-table-ms2.qza",
  sample_table = "../sample-metadata.tsv",
  taxonomy_table = "../taxonomy.qza",
  phylo_tree = "../rooted-tree.qza",
  auto_tidy = TRUE
)

# Valid sample filter (Baquedano vs Yungay)
mt$sample_table <- subset(mt$sample_table, transect_name %in% c("Baquedano", "Yungay"))
mt$tidy_dataset()
mt$tax_table %<>% tidy_taxonomy
mt$filter_pollution(taxa = c("mitochondria", "chloroplast"))
mt$tidy_dataset()
mt$cal_abund()

# Save clean microtable for Part 2 (Network & ML)
saveRDS(mt, "r_outputs/atacama_mt.rds")

# B. Chapter 10.8 & 6.1: PICRUSt2 MetaCyc Pathway LEfSe Analysis
pathway_table <- read.delim("picrust2_work/path_abun_unstrat.tsv", row.names = 1, check.names = FALSE)
data("MetaCyc_pathway_map")
mt_func <- microtable$new(
  otu_table = pathway_table,
  sample_table = mt$sample_table,
  tax_table = MetaCyc_pathway_map
)
mt_func$tidy_dataset()
mt_func$cal_abund(rel = TRUE)

diff_func <- trans_diff$new(dataset = mt_func, method = "lefse", group = "transect_name", alpha = 0.05, p_adjust_method = "none")
p1 <- diff_func$plot_diff_bar(use_number = 1:20, width = 0.7, group_order = c("Baquedano", "Yungay")) +
  ggtitle("PICRUSt2 Predicted MetaCyc Pathways (LEfSe)")
ggsave("r_outputs/01_picrust2_pathway_lefse.jpg", p1, width = 10, height = 7, dpi = 300)

# C. Chapter 6.1: Taxonomic LEfSe Biomarker Bar Plot
diff_tax <- trans_diff$new(dataset = mt, method = "lefse", group = "transect_name", alpha = 0.05, p_adjust_method = "none")
p2 <- diff_tax$plot_diff_bar(use_number = 1:20, width = 0.7, group_order = c("Baquedano", "Yungay")) +
  ggtitle("Taxonomic Biomarkers Across Atacama Transects (LEfSe)")
ggsave("r_outputs/02_taxa_lefse_biomarkers.jpg", p2, width = 10, height = 7, dpi = 300)

print("PART 1 COMPLETED SUCCESSFULLY!")
