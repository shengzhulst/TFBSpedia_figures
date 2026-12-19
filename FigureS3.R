options(bitmapType = "cairo")
######
######package load
######
library(data.table)
library(ggplot2)
library(patchwork)

DATA <- '/home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/paper_final_code/all_data_for_figures/'
FIG  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/figures/'
TAB  <- '/nfs/value/data1/shiting/paper_stuff/methyenrich_tables_figures/temp_tables/'

col_db <- c(UM = '#FF7D29', UniBind = '#FFC96F', Union = '#8B5DFF')
col_bl <- c('% of ENCODE blacklist overlapped' = '#f6b26a', '% of TFBS overlapped' = '#ff3e3e')

BASE <- 34
th <- theme_minimal(base_size = BASE) +
  theme(axis.text = element_text(colour = '#1a1a1a', size = 30), axis.title = element_text(size = BASE),
        strip.text = element_text(face = 'bold', size = BASE), panel.grid.minor = element_blank(),
        legend.title = element_blank(), legend.text = element_text(size = 30), plot.margin = margin(8, 12, 8, 12))
no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(), panel.grid.major.x = element_blank())
pt <- function(x) x / .pt

save_panel <- function(p, name, w, h) {
  ggsave(paste0(FIG, name, '.pdf'), p, width = w, height = h, device = cairo_pdf, bg = 'white')
  ggsave(paste0(FIG, name, '.png'), p, width = w, height = h, dpi = 300, bg = 'white')
}
save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}

##overlap tables of the compare_with_*.R scripts (mm10): functional recall = proportion of TFBS overlapped, biological coverage = proportion of annotation overlapped
read_overlap <- function(file, annotation = NULL) {
  d <- fread(paste0(TAB, file))
  setnames(d, grep('^Proportion_(?!TFBS)', names(d), value = TRUE, perl = TRUE), 'biological_coverage')
  setnames(d, 'Proportion_TFBS_overlap', 'functional_recall')
  if (is.null(annotation)) setnames(d, 1, 'annotation') else d[, annotation := annotation]
  d[, .(annotation, source = sub('Unibind', 'UniBind', source), functional_recall, biological_coverage)]
}

##bars sorted from low to high inside each annotation
bar_plot <- function(d, value, ylab) {
  d <- copy(d)[, v := get(value)][order(annotation, v)]
  d[, key := factor(paste(annotation, source), levels = paste(annotation, source))]
  ggplot(d, aes(key, v, fill = source)) +
    geom_col(width = 0.9, show.legend = FALSE) +
    geom_text(aes(label = sprintf('%.2f', v)), vjust = -0.4, size = pt(26)) +
    facet_wrap(~annotation, scales = 'free', nrow = 1) +
    scale_fill_manual(values = col_db) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(y = ylab) +
    th + no_x + theme(plot.margin = margin(8, 12, 22, 12))
}
recall_coverage <- function(d) bar_plot(d, 'functional_recall', 'Functional recall') / bar_plot(d, 'biological_coverage', 'Biological coverage')

##panel sizes (inches) in the combined figure
W <- c(A = 11, B = 17, C = 7, D = 7, E = 14)
H <- c(A = 13, legend = 1.4, C = 13)


###############
####FigureS3A annotated regulatory elements (mm10)
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/compare_with_evaluation_matrix/compare_with_regulator_elements.R
#################

FigS3A <- read_overlap('TFBS_enhancer_promoters_overlap_proportion_mm10.csv')
FigS3A[, annotation := factor(annotation, levels = c('enhancer.mm10', 'Promoters.mm10'), labels = c('Enhancers', 'Promoters'))]
save_data(FigS3A, 'FigureS3A', 'FigureS3A_mm10_regulatory_elements.tsv')

pS3A <- recall_coverage(FigS3A)
save_panel(pS3A, 'FigureS3A_mm10_regulatory_elements', W['A'], H['A'])


###############
####FigureS3B histone modifications (mm10)
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/compare_with_evaluation_matrix/compare_with_histone_modifcation.R
#################

FigS3B <- read_overlap('TFBS_histone_overlap_proportion_mm10.csv')
save_data(FigS3B, 'FigureS3B', 'FigureS3B_mm10_histone_modifications.tsv')

pS3B <- recall_coverage(FigS3B)
save_panel(pS3B, 'FigureS3B_mm10_histone_modifications', W['B'], H['A'])


###############
####FigureS3C transposable elements (mm10)
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/compare_with_evaluation_matrix/compare_with_TE.R
#################

FigS3C <- read_overlap('Proportion_TFBS_overlap_TE_mm10.csv', 'TE')
save_data(FigS3C, 'FigureS3C', 'FigureS3C_mm10_TE.tsv')

pS3C <- recall_coverage(FigS3C)
save_panel(pS3C, 'FigureS3C_mm10_TE', W['C'], H['C'])


###############
####FigureS3D ENCODE cCREs (mm10)
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/compare_with_evaluation_matrix/compare_with_ENCODE_cCREs.R
#################

FigS3D <- read_overlap('Proportion_TFBS_overlap_cCREs_mm10.csv', 'cCREs')
save_data(FigS3D, 'FigureS3D', 'FigureS3D_mm10_cCREs.tsv')

pS3D <- recall_coverage(FigS3D)
save_panel(pS3D, 'FigureS3D_mm10_cCREs', W['D'], H['C'])


###############
####FigureS3E ENCODE blacklist (mm10)
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/compare_with_evaluation_matrix/compare_with_blacklist_ENCODE.R
#################

FigS3E <- fread(paste0(TAB, 'Proportion_TFBS_overlap_blacklist_mm10.csv'))
FigS3E <- FigS3E[, .(source = sub('Unibind', 'UniBind', source), TFBS_overlapped = Proportion_TFBS_overlap, blacklist_overlapped = Proportion_blacklist_overlap)]
save_data(FigS3E, 'FigureS3E', 'FigureS3E_mm10_ENCODE_blacklist.tsv')

##the TFBS proportion is drawn to the left on a 500 times enlarged scale
TFBS_SCALE <- 500
bl <- rbind(FigS3E[, .(source, type = names(col_bl)[1], value = blacklist_overlapped, x = blacklist_overlapped, text_x = blacklist_overlapped / 2, hjust = 0.5)],
            FigS3E[, .(source, type = names(col_bl)[2], value = TFBS_overlapped, x = -TFBS_overlapped * TFBS_SCALE, text_x = -TFBS_overlapped * TFBS_SCALE - 0.015, hjust = 1)])
pS3E <- ggplot(bl, aes(x, source, fill = type)) +
  geom_col(width = 0.7) +
  geom_text(aes(text_x, label = sprintf('%.2f%%', 100 * value), hjust = hjust), size = pt(26), fontface = 'bold') +
  scale_fill_manual(values = col_bl, guide = guide_legend(nrow = 2)) +
  scale_x_continuous(expand = expansion(mult = c(0.22, 0.02))) +
  labs(x = NULL, y = NULL) +
  th + theme(axis.text.x = element_blank(), panel.grid = element_blank(), legend.position = 'bottom', legend.justification = 'right',
             legend.key.size = unit(1.4, 'lines'))
save_panel(pS3E, 'FigureS3E_mm10_ENCODE_blacklist', W['E'], H['C'])


###############
####FigureS3 combined
###############

db <- data.table(source = names(col_db))[, x := cumsum(shift(nchar(source) * 0.25 + 1.4, fill = 0))]
p_legend <- ggplot(db, aes(x, 0)) +
  geom_point(aes(fill = source), shape = 22, size = 16, stroke = 0.6, show.legend = FALSE) +
  geom_text(aes(x + 0.5, label = source), hjust = 0, size = pt(BASE)) +
  annotate('text', x = -0.7, y = 0, label = 'Databases', hjust = 1, size = pt(BASE), fontface = 'bold') +
  scale_fill_manual(values = col_db) +
  coord_cartesian(xlim = (max(db$x) + 0.5) / 2 + c(-14, 14), ylim = c(-1, 1), expand = FALSE) +
  theme_void()

panel <- function(p) wrap_elements(full = p) + theme(plot.tag = element_text(size = 50, face = 'bold'))
panel_row <- function(p, k) wrap_plots(lapply(p, panel), widths = W[k])
FigS3 <- wrap_plots(panel_row(list(pS3A, pS3B), c('A', 'B')),
                    p_legend,
                    panel_row(list(pS3C, pS3D, pS3E), c('C', 'D', 'E')),
                    ncol = 1, heights = H) +
  plot_annotation(tag_levels = list(c('A', 'B', '', 'C', 'D', 'E')))
save_panel(FigS3, 'FigureS3', 28, sum(H) + 1)
