library(microeco)
library(file2meco)
library(magrittr)
library(ggplot2)
library(igraph)
library(circlize)
library(RColorBrewer)
theme_set(theme_bw())
set.seed(123)

mt <- readRDS("r_outputs/atacama_mt.rds")

# 1. PICRUSt2 Pathway LEfSe (Remove 'NA' or unclassified pathways per Chapter 10.3)
pathway_table <- read.delim("picrust2_work/path_abun_unstrat.tsv", row.names = 1, check.names = FALSE)
data("MetaCyc_pathway_map")
mt_func <- microtable$new(otu_table = pathway_table, sample_table = mt$sample_table, tax_table = MetaCyc_pathway_map)
mt_func$tidy_dataset()
mt_func$cal_abund(rel = TRUE)

for(lvl in names(mt_func$taxa_abund)) {
  mt_func$taxa_abund[[lvl]] <- mt_func$taxa_abund[[lvl]][!grepl("NA$|unclass", rownames(mt_func$taxa_abund[[lvl]])), , drop = FALSE]
}

diff_func <- trans_diff$new(dataset = mt_func, method = "lefse", group = "transect_name", alpha = 0.05, p_adjust_method = "none")
p1 <- diff_func$plot_diff_bar(use_number = 1:20, width = 0.7, group_order = c("Baquedano", "Yungay")) +
  ggtitle("PICRUSt2 Predicted MetaCyc Pathways (LEfSe)")
ggsave("r_outputs/01_picrust2_pathway_lefse.jpg", p1, width = 11, height = 7.5, dpi = 300)

# 2. Network Analysis (Hub-Degree Network & Phylum Chord Diagram per Chapter 6.2)
mt$tax_table$Phylum <- trimws(gsub("p__", "", mt$tax_table$Phylum))
mt$tax_table$Phylum[is.na(mt$tax_table$Phylum) | mt$tax_table$Phylum == ""] <- "Unclassified"

net_obj <- trans_network$new(dataset = mt, cor_method = "spearman", filter_thres = 0.0005)
net_obj$cal_network(COR_p_thres = 0.05, COR_cut = 0.6)
net_obj$cal_module(method = "cluster_fast_greedy")
net_obj$cal_sum_links(taxa_level = "Phylum")

# A. Chord Diagram (Top 8 Phyla with clean clockwise labels)
mat <- net_obj$res_sum_links_pos
top_p <- names(sort(rowSums(mat) + colSums(mat), decreasing = TRUE))[1:min(8, nrow(mat))]
mat <- mat[top_p, top_p]
grid_cols <- setNames(brewer.pal(max(3, length(top_p)), "Set2")[1:length(top_p)], top_p)

jpeg("r_outputs/04a_phylum_network_chord.jpg", width = 3000, height = 3000, res = 300)
circos.clear()
circos.par(start.degree = 90, gap.degree = 4, track.margin = c(-0.01, 0.01), points.overflow.warning = FALSE)
chordDiagram(x = mat, grid.col = grid_cols, transparency = 0.30, directional = 0,
             annotationTrack = "grid", annotationTrackHeight = mm_h(6), preAllocateTracks = list(track.height = 0.38))
circos.track(track.index = 1, panel.fun = function(x, y) {
  xlim = get.cell.meta.data("xlim")
  ylim = get.cell.meta.data("ylim")
  sector.name = get.cell.meta.data("sector.index")
  circos.axis(h = "bottom", labels.cex = 0.72, major.tick.length = mm_y(2.5), labels.niceFacing = TRUE)
  circos.text(mean(xlim), ylim[1] + mm_y(7.5), sector.name, facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 0.95, font = 2)
}, bg.border = NA)
circos.clear()
dev.off()

# B. Co-occurrence Network with Phylum Colors & Hub Degree
g <- net_obj$res_network
deg <- degree(g)
v_size <- 2.5 + (deg / max(deg)) * 8.5
phyla <- trimws(gsub("p__", "", V(g)$Phylum))
phyla[is.na(phyla) | phyla == "" | phyla == "NA"] <- "Unclassified"
uniq_p <- sort(unique(phyla))
pal <- setNames(colorRampPalette(brewer.pal(8, "Set2"))(length(uniq_p)), uniq_p)
V(g)$color <- pal[phyla]
E(g)$color <- ifelse(E(g)$label == "+", adjustcolor("#2b8cbe", alpha.f = 0.55), adjustcolor("#e34a33", alpha.f = 0.65))

jpeg("r_outputs/04b_spider_web_network.jpg", width = 2800, height = 2400, res = 300)
par(mar = c(1, 1, 3, 11), xpd = TRUE)
plot(g, layout = layout_with_fr(g), vertex.label = NA, vertex.size = v_size,
     vertex.frame.color = adjustcolor("white", alpha.f = 0.6), edge.label = NA, edge.width = 0.8, edge.curved = 0.25,
     main = "Atacama Soil Co-occurrence Network (Phylum & Hub Degree)")
legend("topright", inset = c(-0.26, 0.08), legend = uniq_p, pch = 21, pt.bg = pal, pt.cex = 1.7, bty = "n", title = "Node (Phylum)", cex = 0.9)
legend("bottomright", inset = c(-0.26, 0.15), legend = c("Positive (+)", "Negative (-)"), col = c("#2b8cbe", "#e34a33"), lwd = 2.5, bty = "n", title = "Edge Label", cex = 0.9)
dev.off()

print("FIXED ALL 3 PLOTS PERFECTLY!")
