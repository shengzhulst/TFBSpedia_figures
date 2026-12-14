options(bitmapType = "cairo")
######
######package load
######
library(data.table)
library(ggplot2)
library(patchwork)

DATA <- '/home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/paper_final_code/all_data_for_figures/'
FIG  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/figures/'
REV  <- '/nfs/value/data1/shiting/paper_stuff/TFBS_database_tables_figures/revision/revision_data/reviewer2_clinical/Response_Figure5/'

##suggested thresholds
suggested <- c('confidence' = 3, 'importance' = 2)
##light = below the suggested threshold, dark = at or above
col_score <- list('confidence' = c('below' = '#e3dafd', 'pass' = '#8B5DFF'),
                  'importance' = c('below' = '#d3e4f3', 'pass' = '#2C7FB8'))

TXT <- 6.5
th <- theme_classic(base_size = 26) +
  theme(axis.text = element_text(colour = '#1a1a1a', size = 22), axis.title = element_text(size = 26),
        axis.line = element_line(linewidth = 0.9), axis.ticks = element_line(linewidth = 0.9),
        legend.position = 'none', plot.margin = margin(8, 14, 6, 10))
tag_theme <- theme(plot.tag = element_text(size = 34, face = 'bold'))

save_panel <- function(p, name, w, h) {
  ggsave(paste0(FIG, name, '.pdf'), p, width = w, height = h, device = cairo_pdf)
  ggsave(paste0(FIG, name, '.png'), p, width = w, height = h, dpi = 300)
}
save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}
pct_label <- function(x) ifelse(x >= 1, sprintf('%.1f%%', x), ifelse(x >= 0.01, sprintf('%.2f%%', x), '<0.01%'))

##% of the 65,846,641 hg38 TFBSpedia regions at each score (All_revision_part/reviewer2/24_score_threshold.R)
score_dist <- fread(paste0(REV, 'Response_Figure5_score_distribution.tsv'), sep = '\t')

##histogram of the % of regions per score with a kernel density on the same scale and the suggested threshold
score_panel <- function(s, ymax, ybreaks) {
  d <- copy(score_dist[score == s])
  cut <- suggested[[s]]
  col <- col_score[[s]]
  d[, group := ifelse(value >= cut, 'pass', 'below')]
  dens <- density(d$value, weights = d$pct / 100, bw = 0.45, from = min(d$value) - 0.5, to = max(d$value) + 0.5, n = 512)
  dens <- data.table(x = dens$x, y = 100 * dens$y)
  cut_label <- sprintf('Suggested ≥ %d\n%s of regions', cut, pct_label(d[value == cut, pct_ge]))
  ggplot(d, aes(x = value, y = pct)) +
    geom_col(aes(fill = group), width = 0.82) +
    geom_area(data = dens, aes(x = x, y = y), fill = col[['pass']], alpha = 0.10) +
    geom_line(data = dens, aes(x = x, y = y), colour = col[['pass']], linewidth = 1.4) +
    geom_text(aes(label = pct_label(pct)), vjust = -0.5, size = TXT * 0.88) +
    geom_vline(xintercept = cut - 0.5, colour = '#1a1a1a', linetype = 'dashed', linewidth = 1) +
    annotate('text', x = cut - 0.5 + 0.15, y = ymax * 0.97, label = cut_label, hjust = 0, vjust = 1, size = TXT * 1.1,
             fontface = 'bold', colour = col[['pass']], lineheight = 0.95) +
    scale_fill_manual(values = col) +
    scale_x_continuous(breaks = d$value, expand = c(0, 0)) +
    scale_y_continuous(breaks = ybreaks, expand = c(0, 0)) +
    coord_cartesian(xlim = range(d$value) + c(-0.6, 0.6), ylim = c(0, ymax)) +
    labs(x = sprintf('%s score', tools::toTitleCase(s)), y = '% of regions') + th
}


###############
####FigureS4A distribution of the confidence score and the suggested threshold
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/24_score_threshold.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/30_response_figure5.R
#################

save_data(score_dist[score == 'confidence'], 'FigureS4A', 'FigureS4A_confidence_score_distribution.tsv')
pS4A <- score_panel('confidence', 75, seq(0, 60, 20))
save_panel(pS4A, 'FigureS4A_confidence_score_distribution', 11.5, 8)


###############
####FigureS4B distribution of the importance score and the suggested threshold
###############

save_data(score_dist[score == 'importance'], 'FigureS4B', 'FigureS4B_importance_score_distribution.tsv')
pS4B <- score_panel('importance', 45, seq(0, 40, 10))
save_panel(pS4B, 'FigureS4B_importance_score_distribution', 11.5, 8)


###############
####FigureS4 combined
###############

FigS4 <- wrap_plots(pS4A + tag_theme, pS4B + tag_theme, ncol = 2) + plot_annotation(tag_levels = 'A')
save_panel(FigS4, 'FigureS4', 23, 8)
