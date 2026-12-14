options(bitmapType = "cairo")
######
######package load
######
library(data.table)
library(ggplot2)
library(patchwork)
library(ggrepel)

DATA <- '/home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/paper_final_code/all_data_for_figures/'
FIG  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/figures/'
REV  <- '/nfs/value/data1/shiting/paper_stuff/TFBS_database_tables_figures/revision/revision_data/reviewer2_clinical/Response_Figure6/'

col_assay <- c('ChIP-seq' = '#C8553D', 'ATAC-seq' = '#5B5F97', 'DNase-seq' = '#2B7A78')
col_why   <- c('TF or biosample unavailable' = '#5B8E7D', 'Unresolved label' = '#b3b2ad', 'Profiled, not detected' = '#E08A3C')
col_group <- c('Other' = '#a3a29c', 'KRAB zinc finger' = '#5B5F97', 'Pioneer' = '#C8553D')

TXT <- 9.5
th <- theme_classic(base_size = 32) +
  theme(axis.text = element_text(colour = '#1a1a1a', size = 29), axis.title = element_text(size = 32),
        axis.line = element_line(linewidth = 0.9), axis.ticks = element_line(linewidth = 0.9),
        legend.text = element_text(size = 29), legend.title = element_blank(), plot.margin = margin(10, 16, 10, 10))
tag_theme <- theme(plot.tag = element_text(size = 42, face = 'bold'))

save_panel <- function(p, name, w, h) {
  ggsave(paste0(FIG, name, '.pdf'), p, width = w, height = h, device = cairo_pdf)
  ggsave(paste0(FIG, name, '.png'), p, width = w, height = h, dpi = 300)
}
save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}


###############
####FigureS5A TFBSpedia regions by the assays supporting their locus
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/32a_response_figure6_data.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/32_response_figure6.R
#################

venn <- fread(paste0(REV, 'Response_Figure6A_venn.tsv'), sep = '\t')
save_data(venn, 'FigureS5A', 'FigureS5A_venn.tsv')
##circle area roughly follows the number of regions supported by each assay
assay_total <- sapply(c('ChIP-seq' = 'ChIP', 'ATAC-seq' = 'ATAC', 'DNase-seq' = 'DNase'), function(a) venn[grepl(a, class) | class == 'All three', sum(regions)])
circle <- function(x0, y0, r, n = 400) { t <- seq(0, 2 * pi, length.out = n); data.table(x = x0 + r * cos(t), y = y0 + r * sin(t)) }
centre <- data.table(assay = names(col_assay), x0 = c(0, -0.561, 0.488), y0 = c(0.475, -0.33, -0.37), r = sqrt(assay_total / assay_total[['ChIP-seq']]))
circles <- centre[, circle(x0, y0, r), by = assay][, assay := factor(assay, names(col_assay))]
##the two small areas (ChIP + ATAC, ATAC + DNase) are labelled outside the circles with a leader line
position <- data.table(class = c('ChIP only', 'ATAC only', 'DNase only', 'ChIP + ATAC', 'ChIP + DNase', 'ATAC + DNase', 'All three'),
                       x = c(0, -0.97, 0.9, -1.6, 0.54, -0.2, -0.13), y = c(1.0, -0.54, -0.75, 0.95, 0.35, -1.78, -0.16))
venn <- merge(venn, position, by = 'class')
venn[, label := sprintf('%.1f M\n%.1f%%', regions / 1e6, pct)]
leader <- data.table(x = c(-1.3, -0.17), y = c(0.75, -1.55), xend = c(-0.63, -0.08), yend = c(0.26, -0.8))
set_name <- data.table(assay = names(col_assay), x = c(0, -1.4, 1.45), y = c(1.72, -1.42, -1.6))
pS5A <- ggplot() +
  geom_polygon(data = circles, aes(x = x, y = y, fill = assay, colour = assay), alpha = 0.3, linewidth = 1.2) +
  geom_segment(data = leader, aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.8, colour = '#1a1a1a') +
  geom_point(data = leader, aes(x = xend, y = yend), size = 3, colour = '#1a1a1a') +
  geom_text(data = venn, aes(x = x, y = y, label = label), size = TXT, lineheight = 0.9) +
  geom_text(data = set_name, aes(x = x, y = y, label = assay, colour = assay), size = TXT * 1.2, fontface = 'bold') +
  scale_fill_manual(values = col_assay) + scale_colour_manual(values = col_assay) +
  coord_equal(xlim = c(-2.1, 2.1), ylim = c(-2.05, 1.95), expand = FALSE) +
  theme_void() + theme(legend.position = 'none', plot.margin = margin(10, 10, 10, 10))
save_panel(pS5A, 'FigureS5A_assay_venn', 10, 9)


###############
####FigureS5B fold enrichment of annotations in assay-unique and shared regions
###############

annotation <- fread(paste0(REV, 'Response_Figure6B_annotation.tsv'), sep = '\t')
save_data(annotation, 'FigureS5B', 'FigureS5B_annotation.tsv')
group_order <- c('ChIP unique', 'ATAC unique', 'DNase unique', 'Shared (>= 2 assays)')
annotation[, `:=`(group = factor(group, rev(group_order)), feature = factor(feature, unique(feature)))]
pS5B <- ggplot(annotation, aes(x = feature, y = group, fill = log2(fold_enrichment))) +
  geom_tile(colour = 'white', linewidth = 1.5) +
  geom_text(aes(label = sprintf('%.2f', fold_enrichment), colour = abs(log2(fold_enrichment)) > 1.3), size = TXT) +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B', midpoint = 0, limits = c(-2, 2), oob = scales::squish,
                       breaks = -2:2, labels = c('≤ 0.25', '0.5', '1', '2', '≥ 4'), name = 'Fold\nenrichment') +
  scale_colour_manual(values = c('TRUE' = 'white', 'FALSE' = '#1a1a1a'), guide = 'none') +
  scale_x_discrete(labels = function(x) sub('>=', '≥', x), expand = c(0, 0)) +
  scale_y_discrete(labels = function(x) sub('>=', '≥', x), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.title = element_text(size = 29), legend.key.height = unit(1.7, 'cm'))
save_panel(pS5B, 'FigureS5B_annotation_heatmap', 18, 8.5)


###############
####FigureS5C why a TF site is reported by a single assay
###############

why <- fread(paste0(REV, 'Response_Figure6C_why_unique.tsv'), sep = '\t')
save_data(why, 'FigureS5C', 'FigureS5C_why_unique.tsv')
why[, `:=`(set = factor(set, c('ChIP-seq only', 'DNase-seq only', 'ATAC-seq only')), category = factor(category, rev(names(col_why))))]
pS5C <- ggplot(why, aes(x = pct, y = set, fill = category)) +
  geom_col(width = 0.7, colour = 'white', linewidth = 0.6) +
  geom_text(aes(label = ifelse(pct >= 5, sprintf('%.0f%%', pct), ''), group = category), position = position_stack(vjust = 0.5), size = TXT,
            colour = ifelse(why$category == 'TF or biosample unavailable', 'white', '#1a1a1a')) +
  scale_fill_manual(values = col_why, breaks = names(col_why)) +
  scale_x_continuous(expand = c(0, 0), labels = function(x) paste0(x, '%')) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(x = '% of TF sites in single-assay regions', y = NULL) + th +
  theme(legend.position = 'bottom', legend.justification = 'right', legend.key.size = unit(1, 'cm'), plot.margin = margin(10, 60, 10, 10))
save_panel(pS5C, 'FigureS5C_why_unique', 16, 8.5)


###############
####FigureS5D ChIP-seq sites in ChIP-only loci: KRAB zinc fingers, pioneer factors and other TFs
###############

per_tf <- fread(paste0(REV, 'Response_Figure6D_per_TF.tsv'), sep = '\t')
save_data(per_tf, 'FigureS5D', 'FigureS5D_per_TF.tsv')
wilcoxon <- fread(paste0(REV, 'Response_Figure6D_wilcoxon.tsv'), sep = '\t')
save_data(wilcoxon, 'FigureS5D', 'FigureS5D_wilcoxon.tsv')
per_tf[, group := factor(group, names(col_group))]
group_label <- setNames(sprintf('%s\n(n = %d)', c('Other TFs', 'KRAB zinc\nfingers', 'Pioneer\nfactors'), per_tf[, .N, keyby = group]$N), names(col_group))
p_label <- function(p) { e <- floor(log10(p)); sprintf('italic(p) == "%.1f" %%*%% 10^%d', p / 10^e, e) }
bracket <- data.table(x = c(1, 1), xend = c(2, 3), y = c(101, 111),
                      label = c(p_label(wilcoxon[group == 'KRAB zinc finger', p]), p_label(wilcoxon[group == 'Pioneer', p])))
set.seed(1)
pS5D <- ggplot(per_tf, aes(x = group, y = pct_chip_only_locus)) +
  geom_jitter(aes(colour = group), width = 0.22, height = 0, size = 1.8, alpha = 0.45) +
  geom_boxplot(aes(fill = group), width = 0.5, outlier.shape = NA, alpha = 0.75, linewidth = 0.9, colour = '#1a1a1a') +
  geom_text_repel(data = per_tf[group == 'Pioneer' & pct_chip_only_locus > 26], aes(label = TF), size = TXT * 0.9, nudge_x = 0.45, direction = 'y',
                  hjust = 0, segment.size = 0.4, colour = col_group[['Pioneer']], fontface = 'bold', seed = 1) +
  geom_segment(data = bracket, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.9) +
  geom_text(data = bracket, aes(x = (x + xend) / 2, y = y + 4, label = label), size = TXT * 1.05, parse = TRUE) +
  scale_fill_manual(values = col_group, guide = 'none') + scale_colour_manual(values = col_group, guide = 'none') +
  scale_x_discrete(labels = group_label, expand = expansion(add = c(0.6, 1.1))) +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 120), expand = c(0, 0)) +
  labs(x = NULL, y = '% of ChIP-seq sites in\nChIP-only loci, per TF') + th
save_panel(pS5D, 'FigureS5D_pioneer_KRAB_ChIP_only', 11, 10)


###############
####FigureS5 combined
###############

tag <- function(p, t) wrap_elements(full = p + labs(tag = t) + tag_theme)
FigS5 <- (tag(pS5A, 'A') + tag(pS5B, 'B') + plot_layout(widths = c(0.75, 1.4))) /
  (tag(pS5C, 'C') + tag(pS5D, 'D') + plot_layout(widths = c(1.35, 0.8))) +
  plot_layout(heights = c(1, 1.15))
save_panel(FigS5, 'FigureS5', 30, 22.5)
