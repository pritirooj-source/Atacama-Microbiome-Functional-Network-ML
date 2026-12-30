library(microeco)
library(magrittr)
library(ggplot2)
library(igraph)
library(circlize)
theme_set(theme_bw())
set.seed(123)

mt <- readRDS("r_outputs/atacama_mt.rds")

# 1. Venn Diagram (Chapter 4.2: trans_venn) - Baquedano vs Yungay Shared & Unique ASVs
mt_group <- mt$merge_samples("transect_name")
venn_obj <- trans_venn$new(dataset = mt_group, ratio = "seqratio")
p_venn <- venn_obj$plot_venn(text_name_size = 4.5, text_size = 4) +
  coord_fixed(ratio = 1) +
  scale_x_continuous(expand = expansion(mult = 0.30)) +
  labs(title = "Shared & Unique ASVs Across Atacama Transects") +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold", margin = margin(b = 15)))
ggsave("r_outputs/03_venn_diagram.jpg", p_venn, width = 8.4, height = 6.5, dpi = 300)

# 2. Co-occurrence Network & Topology Metrics (Chapter 6.2: trans_network)
net_obj <- trans_network$new(dataset = mt, cor_method = "spearman", filter_thres = 0.0005)
net_obj$cal_network(COR_p_thres = 0.05, COR_cut = 0.6)
net_obj$cal_module(method = "cluster_fast_greedy")
net_obj$cal_network_attr()
write.csv(net_obj$res_network_attr, "r_outputs/network_topology_stats.csv")

# 3. Machine Learning Biomarker Discovery (Chapter 6.4: trans_classifier - Random Forest & ROC-AUC)
ml_obj <- trans_classifier$new(dataset = mt, y.response = "transect_name", x.predictors = "Genus")
ml_obj$cal_split(prop.train = 0.7)
ml_obj$set_trainControl()
ml_obj$cal_train(method = "rf")
ml_obj$cal_predict()
ml_obj$cal_ROC()

p_roc <- ml_obj$plot_ROC(size = 1.0, alpha = 0.85) +
  labs(title = "Random Forest Classification ROC-AUC Curve", color = "Transect (ROC-AUC)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold", margin = margin(b = 12)),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.key.height = unit(1.1, "cm"),
    legend.background = element_rect(color = "grey80", fill = "white")
  )
ggsave("r_outputs/05_ml_random_forest_roc.jpg", p_roc, width = 8, height = 6, dpi = 300)

ml_obj$cal_feature_imp()
p_imp <- ml_obj$plot_feature_imp(use_number = 1:15, colour = "#2b5c8f", fill = "#2b5c8f", width = 0.7) +
  ggtitle("Top 15 Machine Learning Biomarker Genera (Random Forest)")
ggsave("r_outputs/06_ml_top_biomarkers.jpg", p_imp, width = 9, height = 6.5, dpi = 300)

print("ALL JOURNAL-GRADE FIGURES GENERATED SUCCESSFULLY!")
