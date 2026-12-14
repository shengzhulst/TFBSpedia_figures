options(bitmapType = "cairo")
######
######package load
######
library(data.table)
library(ggplot2)
library(patchwork)
library(ggseqlogo)
library(ggtext)
library(RColorBrewer)

DATA <- '/home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/paper_final_code/all_data_for_figures/'
FIG  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/figures/'
SQL  <- '/nfs/value/data1/shiting/methy_enrich_chip_WGBS_preprocessing/TFBS_database_final/sql_files/revision_sql/'
REV  <- '/nfs/value/data1/shiting/paper_stuff/TFBS_database_tables_figures/revision/revision_figures/'
CASE <- '/nfs/value/data1/shiting/paper_stuff/TFBS_database_tables_figures/revision/revision_data/reviewer2_clinical/Response_Figure4/'

col_TFBS <- c('UniBind' = '#FFC96F', 'UM' = '#FF7D29', 'Factorbook' = '#FEFFD2', 'ENCODE_footprint' = '#ACD793',
              'RegulomeDB' = '#5E9F5F', 'Union' = '#8B5DFF')
col_score <- setNames(rev(brewer.pal(9, 'RdBu')), -1:7)
col_assay <- c('ChIP-seq' = '#264653', 'ATAC-seq' = '#2A9D8F', 'DNase-seq' = '#BC4749')
col_query <- c(salmon = '#FFA78C', teal = '#8FD0C3', sand = '#FBE0A8', mint = '#B9EADF', peach = '#FFE0A8', cream = '#FFF3DC',
               ink = '#1F4E4F', grey = '#6B6B7B', green = '#5DB5A4', blue = '#00A9E0', brown = '#C98A4B')
col_class <- c('P/LP' = '#d62728', 'B/LB' = '#8a8984')
col_variant <- '#d62728'
col_importance <- '#2C7FB8'
evidence_type <- c('ChIP-seq', 'Predicted (ATAC-seq / DNase-seq)')

TXT <- 6.5
th <- theme_classic(base_size = 26) +
  theme(axis.text = element_text(colour = '#1a1a1a', size = 22), axis.title = element_text(size = 26),
        axis.line = element_line(linewidth = 0.9), axis.ticks = element_line(linewidth = 0.9),
        plot.margin = margin(4, 6, 4, 6))
tag_theme <- theme(plot.tag = element_text(size = 34, face = 'bold'))

save_panel <- function(p, name, w, h) {
  ggsave(paste0(FIG, name, '.pdf'), p, width = w, height = h, device = cairo_pdf, bg = 'white', limitsize = FALSE)
  ggsave(paste0(FIG, name, '.png'), p, width = w, height = h, dpi = 300, bg = 'white', limitsize = FALSE)
}
save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}
##panel data of the locus and ClinVar panels (written by the reviewer2 scripts named above each panel), copied to the panel folder
read_data <- function(source_panel, name, panel) {
  d <- fread(paste0(CASE, source_panel, '/', name), sep = '\t')
  save_data(d, panel, sub(source_panel, panel, name))
  d
}

##schematic panels are drawn in canvas units, 10 units = 1 inch
rr <- function(x0, x1, y0, y1, r = 2, n = 12) {
  r <- min(r, (x1 - x0) / 2, (y1 - y0) / 2); a <- seq(0, pi / 2, length.out = n)
  list(x = c(x1 - r + r * cos(a), x0 + r - r * sin(a), x0 + r - r * cos(a), x1 - r + r * sin(a)),
       y = c(y1 - r + r * sin(a), y1 - r + r * cos(a), y0 + r - r * sin(a), y0 + r - r * cos(a)))
}
box <- function(x0, x1, y0, y1, fill = 'white', colour = NA, r = 2, lw = 0.8) {
  p <- rr(x0, x1, y0, y1, r); annotate('polygon', x = p$x, y = p$y, fill = fill, colour = colour, linewidth = lw)
}
txt <- function(x, y, label, size = 6, colour = '#1a1a1a', face = 'plain', hjust = 0.5, vjust = 0.5, lh = 0.95)
  annotate('text', x = x, y = y, label = label, size = size, colour = colour, fontface = face, hjust = hjust, vjust = vjust, lineheight = lh)
arrow_h <- function(x0, x1, y, colour, lw = 3.2)
  annotate('segment', x = x0, xend = x1, y = y, yend = y, colour = colour, linewidth = lw, lineend = 'round', linejoin = 'round',
           arrow = arrow(length = unit(0.34, 'in'), angle = 35))
canvas <- function(w, h) list(coord_fixed(xlim = c(0, w), ylim = c(0, h), expand = FALSE), theme_void(),
                              theme(plot.background = element_rect(fill = 'white', colour = NA)))

##panel sizes (inches) in the combined figure: [A B / C / D] beside [E / F G]
W <- c(left = 28, right = 24, A = 14, C = 27.5, D = 27.5, E = 24, F = 15, G = 9)
H <- c(A = 7.2, legend = 0.9, C = 6.2, D = 14.1)


###############
####Figure4A importance score of TFBSpedia regions by confidence score
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/code_to_make_published_paper_figures_tables/score_part.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/Task1/09_rebuild_scores_hg38v2.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/Task1/10_figures_hg38v2.R
#################

##scores and number of cells / tissues of every region of the corrected hg38 build
score <- Reduce(function(a, b) merge(a, b, by = 'ID'),
                list(fread(paste0(SQL, 'hg38v2_master_confident_score.txt'), select = c('ID', 'confident_score')),
                     fread(paste0(SQL, 'hg38v2_master_importance_score.txt'), select = c('ID', 'importance_score')),
                     fread(paste0(SQL, 'hg38v2_region_cell_tf_counts.txt'), select = c('ID', 'n_cells'))))
nrow(score)

Fig4A <- score[, .(regions = .N), keyby = .(confidence_score = confident_score, importance_score)]
Fig4A[, proportion := regions / sum(regions), by = confidence_score]
save_data(Fig4A, 'Figure4A', 'Figure4A_importance_by_confidence_score.tsv')

score_bar <- function(d, x, xlab) {
  ggplot(d, aes(factor(get(x)), proportion, fill = factor(importance_score, names(col_score)))) +
    geom_col(width = 0.9) +
    scale_fill_manual(values = col_score, guide = 'none') +
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.01))) +
    labs(x = xlab, y = 'Proportion') +
    theme_minimal(base_size = 26) +
    theme(axis.text = element_text(colour = '#1a1a1a', size = 22), axis.title = element_text(size = 26), plot.margin = margin(8, 14, 6, 10))
}
pA <- score_bar(Fig4A, 'confidence_score', 'Confidence Score')
save_panel(pA, 'Figure4A_importance_by_confidence_score', W['A'], H['A'])


###############
####Figure4B importance score of TFBSpedia regions by number of cells / tissues
###############

cell_group <- c('1', '2', '3–5', '>5')
Fig4B <- score[n_cells > 0, .(regions = .N), keyby = .(cell_group = cut(n_cells, breaks = c(0, 1, 2, 5, Inf), labels = cell_group), importance_score)]
Fig4B[, proportion := regions / sum(regions), by = cell_group]
save_data(Fig4B, 'Figure4B', 'Figure4B_importance_by_number_of_cells.tsv')

pB <- score_bar(Fig4B, 'cell_group', 'Number of Cells/Tissues')
save_panel(pB, 'Figure4B_importance_by_number_of_cells', W['A'], H['A'])

key <- data.table(score = names(col_score), x = seq_along(col_score) * 1.5)
p_legend <- ggplot(key, aes(x, 0)) +
  geom_point(aes(fill = score), shape = 22, size = 11, stroke = 0, show.legend = FALSE) +
  geom_text(aes(x + 0.35, label = sub('-', '−', score)), hjust = 0, size = 22 / .pt) +
  annotate('text', x = 0.9, y = 0, label = 'Importance Score', hjust = 1, size = 26 / .pt) +
  scale_fill_manual(values = col_score) +
  coord_cartesian(xlim = 5.5 + c(-22, 22), ylim = c(-1, 1), expand = FALSE) +
  theme_void()


###############
####Figure4C query of TFBSpedia by TF name or regions of interest
###############

FigC <- c(w = 275, h = 62)
helix <- data.table(t = seq(0, 2.5 * pi, length.out = 200))[, `:=`(y = 31 + 22 * t / (2.5 * pi), x1 = 28 + 6 * sin(t), x2 = 28 - 6 * sin(t))]
rung <- helix[c(22, 40, 58, 104, 122, 140, 184)]
ellipse <- function(x0, y0, rx, ry, from = 0, to = 2 * pi) { a <- seq(from, to, length.out = 80); data.table(x = x0 + rx * cos(a), y = y0 + ry * sin(a)) }
disc_y <- c(13, 19, 25)
cylinder <- rbind(ellipse(157, 13, 8.5, 2.6, pi, 2 * pi), ellipse(157, 31, 8.5, 2.6, 0, pi))
detail <- data.table(y = c(30.5, 24.5, 18.5, 11.5), colour = col_query[c('grey', 'salmon', 'green', 'blue')],
                     label = c('Chr, start, end', 'Cell lines, Tissue', 'Cofactors', 'Overlapped\nannotations'))
score_key <- data.table(y = c(27.5, 19.5, 12), width = c(19, 16, 12.5), fill = col_query[c('teal', 'blue', 'salmon')], label = c('7', '5', '4'))

pC <- ggplot() +
  box(6, 50, 3, 59, fill = col_query[['salmon']], r = 5) +
  geom_path(data = helix, aes(x1, y), colour = col_query[['cream']], linewidth = 5.5, lineend = 'round') +
  geom_path(data = helix, aes(x2, y), colour = col_query[['cream']], linewidth = 5.5, lineend = 'round') +
  geom_segment(data = rung, aes(x = x1, xend = x2, y = y, yend = y), colour = col_query[['cream']], linewidth = 2.6) +
  txt(28, 16, 'TF\nName', size = 13, colour = col_query[['ink']], face = 'bold') +
  box(55, 99, 3, 59, fill = col_query[['teal']], r = 5) +
  annotate('segment', x = 62, xend = 92, y = 41, yend = 41, colour = col_query[['grey']], linewidth = 3.2) +
  box(70, 84, 37, 45, fill = col_query[['green']], r = 2) +
  annotate('rect', xmin = 73, xmax = 81, ymin = 39.2, ymax = 42.8, fill = col_query[['salmon']]) +
  txt(77, 18, 'Interested\nRegions', size = 10.5, colour = col_query[['ink']], face = 'bold') +
  arrow_h(102, 112, 31, col_query[['grey']]) +
  box(115, 170, 3, 59, fill = col_query[['sand']], r = 5) +
  txt(142.5, 50.5, 'Query', size = 13, colour = col_query[['ink']], face = 'bold') +
  box(121, 155, 12, 42, fill = col_query[['cream']], colour = col_query[['grey']], r = 1.2, lw = 2.2) +
  annotate('rect', xmin = 121.7, xmax = 154.3, ymin = 36.2, ymax = 41.3, fill = col_query[['salmon']]) +
  annotate('segment', x = 121, xend = 155, y = 36, yend = 36, colour = col_query[['grey']], linewidth = 2.2) +
  annotate('point', x = c(125, 128.5, 132), y = 38.8, colour = col_query[['cream']], size = 4.5) +
  box(125, 146, 28.5, 31.5, fill = col_query[['teal']], r = 1.5) +
  box(125, 146, 23.4, 24.6, fill = '#CFE8D8', r = 0.6) + box(125, 139, 19.2, 20.4, fill = '#CFE8D8', r = 0.6) +
  geom_polygon(data = cylinder, aes(x, y), fill = col_query[['teal']], colour = col_query[['green']], linewidth = 2.2) +
  geom_polygon(data = ellipse(157, 31, 8.5, 2.6), aes(x, y), fill = '#CFEBD9', colour = col_query[['green']], linewidth = 2.2) +
  lapply(disc_y[-1], function(y0) geom_path(data = ellipse(157, y0, 8.5, 2.6, pi, 2 * pi), aes(x, y), colour = col_query[['green']], linewidth = 2.2)) +
  arrow_h(172.5, 182.5, 31, col_query[['grey']]) +
  box(186, 231, 3, 59, fill = col_query[['mint']], r = 5) +
  txt(208.5, 46, 'TFBS\nDetails', size = 13, colour = col_query[['ink']], face = 'bold') +
  annotate('point', x = 192.5, y = detail$y, colour = detail$colour, size = 8) +
  txt(213, detail$y, detail$label, size = 7.4, colour = col_query[['ink']], face = 'bold') +
  box(231, 269, 3, 59, fill = col_query[['peach']], r = 5) +
  txt(250, 46, 'TFBS\nScores', size = 13, colour = col_query[['brown']], face = 'bold') +
  annotate('rect', xmin = 236, xmax = 236 + score_key$width, ymin = score_key$y - 2.6, ymax = score_key$y + 2.6, fill = score_key$fill) +
  txt(260, score_key$y, score_key$label, size = 8.5, face = 'bold') +
  canvas(FigC[['w']], FigC[['h']])
save_panel(pC, 'Figure4C_TFBSpedia_query', W['C'], H['C'])


###############
####Figure4D data integrated in TFBSpedia: experiments per database and assay, functional annotation data sets
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/33_experiment_provenance.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer3/07_mouse_summary_numbers.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer3/07c_mouse_chip_experiment_overlap.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer3/07d_annotation_layer_numbers.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer3/08_TFBSpedia_summary_human_mouse.R
#################

Fig4D <- fread(paste0(REV, 'R3Task4_summary_human_mouse_values.tsv'), sep = '\t')
setnames(Fig4D, c('row', 'species', 'assay', 'value'))
Fig4D_annotation <- fread(paste0(REV, 'R3Task4_annotation_layer_numbers.tsv'), sep = '\t')
Fig4D_regions <- data.table(species = c('Human', 'Mouse'), regions = c(nrow(score), fread(paste0(REV, 'R3Task4_mm10_totals.tsv'))$regions))
Fig4D_regions
save_data(Fig4D, 'Figure4D', 'Figure4D_experiments_and_TFs.tsv')
save_data(Fig4D_annotation, 'Figure4D', 'Figure4D_functional_annotation.tsv')
save_data(Fig4D_regions, 'Figure4D', 'Figure4D_TFBS_regions.tsv')

million <- function(x, digits) sprintf(paste0('%.', digits, 'f M'), x / 1e6)
number <- function(x) ifelse(is.na(x), '–', ifelse(x >= 1e5, million(x, 2), formatC(x, big.mark = ',', format = 'd')))
assay_col <- data.table(species = c('Human', 'Human', 'Human', 'Mouse', 'Mouse'), assay = c('ChIP-seq', 'ATAC-seq', 'DNase-seq', 'ChIP-seq', 'ATAC-seq'),
                        x = c(50, 71.5, 93, 116.5, 138))
database <- c('UniBind', 'UM', 'Factorbook', 'RegulomeDB', 'ENCODE footprint')
annotation_label <- c('Enhancers / promoters', 'ENCODE cCREs', 'ENCODE rE2G', 'Codebook ChIP / GHT-SELEX', 'Histone marks', 'GWAS Catalog', 'GTEx eQTLs',
                      'Variable CpGs', 'Transposable elements', 'ENCODE Blacklist')
INK <- '#1a1a1a'; MUTED <- '#5f6368'; PANEL <- '#F5F6F8'; LINE <- '#C9CDD3'; RED <- '#C1121F'; BAND <- '#DDE1E6'

##one frame with the TFBSpedia header on top; inside it the database x assay matrix (left) and the annotation data sets (right)
ox <- 3; oy <- 2; cw <- 20; matrix_w <- 151; annotation_w <- 114
FigD <- c(w = ox + matrix_w + 4 + annotation_w + ox, h = 141)
X <- function(x) x + ox; Y <- function(y) y + oy

L <- list(box(1, FigD[['w']] - 1, 1, FigD[['h']] - 1, fill = col_TFBS[['Union']], r = 5),
          box(2.5, FigD[['w']] - 2.5, 2.5, Y(119.5), fill = 'white', r = 3.6),
          txt(9, 131, 'TFBSpedia', size = 15.5, colour = 'white', face = 'bold', hjust = 0),
          txt(93, 131, 'Human', size = 10.5, colour = 'white', hjust = 0),
          txt(113, 131, million(Fig4D_regions[species == 'Human', regions], 1), size = 15.5, colour = 'white', face = 'bold', hjust = 0),
          txt(158, 131, 'Mouse', size = 10.5, colour = 'white', hjust = 0),
          txt(178, 131, million(Fig4D_regions[species == 'Mouse', regions], 1), size = 15.5, colour = 'white', face = 'bold', hjust = 0),
          txt(FigD[['w']] - 9, 131, 'TFBS regions', size = 10.5, colour = 'white', hjust = 1),
          box(X(2), X(matrix_w), Y(3), Y(117.5), fill = PANEL, r = 3))
for (s in c('Human', 'Mouse')) {
  xr <- range(assay_col[species == s, x])
  L <- c(L, list(box(X(xr[1] - cw / 2), X(xr[2] + cw / 2), Y(105.5), Y(114.5), fill = BAND, r = 2), txt(X(mean(xr)), Y(110), s, size = 12, face = 'bold')))
}
for (j in seq_len(nrow(assay_col)))
  L <- c(L, list(box(X(assay_col$x[j] - cw / 2), X(assay_col$x[j] + cw / 2), Y(94), Y(103), fill = col_assay[[assay_col$assay[j]]], r = 1.8),
                 txt(X(assay_col$x[j]), Y(98.5), assay_col$assay[j], size = 7.7, colour = 'white', face = 'bold')))
for (i in seq_along(database)) {
  y <- Y(86.3 - (i - 1) * 11.2); fill <- col_TFBS[[sub(' ', '_', database[i])]]
  L <- c(L, list(box(X(4.5), X(38), y - 4.9, y + 4.9, fill = fill, colour = INK, r = 4.9, lw = 0.4), txt(X(21.25), y, database[i], size = 8.7)))
  for (j in seq_len(nrow(assay_col))) {
    k <- Fig4D[row == database[i] & species == assay_col$species[j] & assay == assay_col$assay[j]]
    L <- c(L, list(box(X(assay_col$x[j] - cw / 2), X(assay_col$x[j] + cw / 2), y - 5.1, y + 5.1, fill = if (nrow(k)) fill else 'white', colour = LINE, r = 1.4, lw = 0.5)))
    if (nrow(k)) L <- c(L, list(txt(X(assay_col$x[j]), y, k$value, size = 13, face = 'bold')))
  }
}
L <- c(L, list(annotate('segment', x = X(4.5), xend = X(matrix_w - 2.5), y = Y(33.5), yend = Y(33.5), colour = LINE, linewidth = 0.7)))
total_y <- c(Experiments = 24.5, TFs = 11.5)
for (r in names(total_y)) {
  L <- c(L, list(txt(X(38), Y(total_y[[r]]), r, size = 10.2, colour = MUTED, face = 'bold', hjust = 1)))
  for (j in seq_len(nrow(assay_col)))
    L <- c(L, list(txt(X(assay_col$x[j]), Y(total_y[[r]]), Fig4D[row == r & species == assay_col$species[j] & assay == assay_col$assay[j], value],
                       size = 13.5, face = 'bold', colour = col_assay[[assay_col$assay[j]]])))
}
x0 <- ox + matrix_w + 4; x1 <- x0 + annotation_w; xh <- x0 + 61; xm <- x0 + 80.5; xu <- x0 + 91.5
L <- c(L, list(box(x0, x1, Y(3), Y(117.5), fill = PANEL, r = 3), txt(x0 + 4, Y(110), 'Functional\nannotation', size = 8.8, face = 'bold', hjust = 0, lh = 0.85),
               box(xh - 9.2, xh + 9.2, Y(105.5), Y(114.5), fill = BAND, r = 2), txt(xh, Y(110), 'Human', size = 9.4, face = 'bold'),
               box(xm - 9.2, xm + 9.2, Y(105.5), Y(114.5), fill = BAND, r = 2), txt(xm, Y(110), 'Mouse', size = 9.4, face = 'bold')))
for (i in seq_len(nrow(Fig4D_annotation))) {
  y <- Y(96.6 - (i - 1) * 9.75); blacklist <- Fig4D_annotation$layer[i] == 'ENCODE Blacklist'; ink <- if (blacklist) RED else INK
  L <- c(L, list(box(x0 + 2, x1 - 2, y - 4.4, y + 4.4, fill = 'white', colour = if (blacklist) RED else LINE, r = 1.4, lw = 0.6),
                 txt(x0 + 4, y, annotation_label[i], size = 8.3, hjust = 0, colour = ink),
                 txt(xh, y, number(Fig4D_annotation$human[i]), size = 9.8, face = 'bold', colour = ink),
                 txt(xm, y, number(Fig4D_annotation$mouse[i]), size = 9.8, face = 'bold', colour = if (is.na(Fig4D_annotation$mouse[i])) MUTED else ink),
                 txt(xu, y, Fig4D_annotation$unit[i], size = 7, hjust = 0, colour = if (blacklist) RED else MUTED)))
}
pD <- ggplot() + L + canvas(FigD[['w']], FigD[['h']])
save_panel(pD, 'Figure4D_TFBSpedia_data_overview', W['D'], H['D'])


###############
####helpers of the locus panels (Figure4E, Figure4F)
###############

##side column without axes, sharing the y range of the panel next to it
side_panel <- function(ylim) list(scale_x_continuous(limits = c(0, 1), expand = c(0, 0)),
                                  coord_cartesian(ylim = ylim, expand = FALSE, clip = 'off'),
                                  theme_void(), theme(plot.margin = margin(4, 6, 4, 6)))
variant_line <- function() geom_vline(xintercept = 0, colour = col_variant, linetype = 'dashed', linewidth = 1)
variant_label <- function(y, label) annotate('label', x = 0, y = y, label = label, colour = col_variant, size = TXT, fontface = 'bold',
                                             fill = 'white', border.colour = NA, label.padding = unit(0.1, 'lines'))
separator <- ggplot() + annotate('segment', x = 0, xend = 1, y = 0.5, yend = 0.5, colour = '#8a8984', linetype = 'dashed', linewidth = 0.8) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void()
##motif logo, red box on the variant position
logo_grob <- function(d) {
  m <- t(as.matrix(d[order(position), .(A, C, G, T)]))
  g <- ggplot() + geom_logo(m, method = 'bits') + coord_cartesian(ylim = c(0, 2), expand = FALSE, clip = 'off') +
    theme_void() + theme(legend.position = 'none', plot.margin = margin(0, 0, 0, 0))
  v <- d$variant_position[1]
  if (!is.na(v)) g <- g + annotate('rect', xmin = v - 0.5, xmax = v + 0.5, ymin = 0, ymax = 2, fill = NA, colour = col_variant, linewidth = 1.1)
  ggplotGrob(g)
}
site_scales <- function(sites) list(
  scale_fill_manual(name = 'Database', values = col_TFBS, breaks = intersect(names(col_TFBS), sites$database)),
  scale_linetype_manual(name = 'Evidence', values = setNames(c('solid', 'dashed'), evidence_type),
                        breaks = intersect(evidence_type, sites$evidence)),
  scale_shape_manual(name = 'Cell label', values = c(1, 1)))
##legend block centred above a locus panel
legend_block <- function(sites, cell_key = NULL) {
  p <- ggplot(sites) +
    geom_rect(aes(xmin = x0, xmax = x1, ymin = 0, ymax = 1, fill = database, linetype = evidence), colour = '#1a1a1a', linewidth = 0.8) +
    site_scales(sites) + coord_cartesian(xlim = c(1e4, 1e4 + 1), ylim = c(1e4, 1e4 + 1)) + theme_void() +
    theme(legend.position = 'inside', legend.position.inside = c(0.5, 0.5), legend.justification.inside = c(0.5, 0.5),
          legend.direction = 'horizontal', legend.box = 'vertical', legend.box.just = 'left', legend.spacing.y = unit(10, 'pt'),
          legend.key.width = unit(1.2, 'cm'), legend.key.height = unit(0.75, 'cm'), legend.key.spacing.x = unit(16, 'pt'),
          legend.title = element_textbox(size = 22, face = 'bold', width = unit(5, 'cm'), halign = 0, valign = 0.5),
          legend.title.position = 'left', legend.text = element_markdown(size = 22, margin = margin(l = 6))) +
    guides(fill = guide_legend(nrow = 1, order = 1, override.aes = list(colour = '#1a1a1a', linewidth = 0.5, linetype = 'solid')),
           linetype = guide_legend(nrow = 1, order = 2, override.aes = list(fill = 'white', colour = '#1a1a1a')),
           shape = guide_legend(nrow = 1, order = 3, theme = theme(legend.key.width = unit(0, 'pt'))))
  if (!is.null(cell_key))
    p <- p + geom_point(data = data.frame(x = 0, y = 0, k = factor(cell_key, cell_key)), aes(x, y, shape = k), inherit.aes = FALSE,
                        alpha = 0, size = 0, key_glyph = draw_key_blank)
  p
}
score_note <- function(ylim) ggplot() +
  annotate('text', x = 0.02, y = mean(ylim), hjust = 0, size = TXT * 0.9, colour = '#3b2a7a', label = 'C: confidence\nI: importance',
           lineheight = 1.1) + side_panel(ylim)



###############
####Figure4E TF sites around rs339331 (RFX6 locus, prostate cancer) grouped by motif similarity
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/18_rs339331_locus_annotated.R
#################

rowsE  <- read_data('Response_Figure4A', 'Response_Figure4A_TF_rows.tsv', 'Figure4E')
sitesE <- read_data('Response_Figure4A', 'Response_Figure4A_TF_sites.tsv', 'Figure4E')
logosE <- read_data('Response_Figure4A', 'Response_Figure4A_motif_logos.tsv', 'Figure4E')
regE   <- read_data('Response_Figure4A', 'Response_Figure4A_TFBSpedia_regions.tsv', 'Figure4E')

halfE <- 35
topE <- sum(rowsE$row_height)
ylimE <- c(0, topE + 1.1)
bandE <- rowsE[, .(ymin = min(y - row_height / 2), ymax = max(y + row_height / 2)), by = .(group, motif_group)]
bandE[, `:=`(yc = (ymin + ymax) / 2, hh = pmin((ymax - ymin) / 2 - 0.12, 0.62))]
shadeE <- function(xmin = -Inf, xmax = Inf) annotate('rect', xmin = xmin, xmax = xmax, ymin = bandE[group %% 2 == 1, ymin],
                                                     ymax = bandE[group %% 2 == 1, ymax], fill = '#f1efe8')

pE_motif <- ggplot() + shadeE()
for (i in seq_len(nrow(bandE)))
  pE_motif <- pE_motif + annotation_custom(logo_grob(logosE[motif_group == bandE$motif_group[i]]), xmin = 0.02, xmax = 0.58,
                                               ymin = bandE$yc[i] - bandE$hh[i], ymax = bandE$yc[i] + bandE$hh[i])
pE_motif <- pE_motif + geom_text(data = bandE, aes(x = 0.62, y = yc, label = motif_group), hjust = 0, size = TXT) +
  annotate('text', x = 0.02, y = topE + 0.5, label = 'Motif', hjust = 0, size = TXT, fontface = 'bold') + side_panel(ylimE)

pE_sites <- ggplot(sitesE) + shadeE(-halfE - 1, halfE + 1) + variant_line() +
  geom_rect(aes(xmin = x0 - 0.5, xmax = x1 + 0.5, ymin = y - 0.12, ymax = y + 0.12, fill = database, linetype = evidence),
            colour = '#1a1a1a', linewidth = 0.8) +
  variant_label(topE + 0.5, 'rs339331 (T/C)') + site_scales(sitesE) +
  scale_y_continuous(breaks = rowsE$y, labels = parse(text = ifelse(rowsE$tf_symbol == 'HOXB13', 'bold("HOXB13")',
                                                                     sprintf('"%s"', rowsE$tf_symbol)))) +
  coord_cartesian(xlim = c(-halfE - 1, halfE + 1), ylim = ylimE, expand = FALSE, clip = 'off') +
  labs(x = NULL, y = NULL) + th +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), axis.text.x = element_blank(), legend.position = 'none')

pE_cells <- ggplot(rowsE) + shadeE() +
  geom_richtext(aes(x = 0.02, y = y, label = cells), hjust = 0, size = TXT * 0.92, fill = NA, label.colour = NA, lineheight = 1) +
  annotate('text', x = 0.02, y = topE + 0.5, label = 'Cells / tissues', hjust = 0, size = TXT, fontface = 'bold') + side_panel(ylimE)

regE[, label := ifelse(x1 - x0 >= 9, sprintf('C%d  I%d', confidence, importance), '')]
ylimE_reg <- c(0.4, max(regE$lane) + 0.6)
pE_regions <- ggplot(regE) + variant_line() +
  geom_rect(aes(xmin = x0 - 0.5, xmax = x1 + 0.5, ymin = lane - 0.36, ymax = lane + 0.36, alpha = on_variant), fill = col_TFBS[['Union']]) +
  geom_text(aes(x = (x0 + x1) / 2, y = lane, label = label, colour = on_variant), size = TXT * 0.85, fontface = 'bold') +
  scale_alpha_manual(values = c('TRUE' = 1, 'FALSE' = 0.4), guide = 'none') +
  scale_colour_manual(values = c('TRUE' = 'white', 'FALSE' = '#3b2a7a'), guide = 'none') +
  scale_y_continuous(breaks = mean(range(regE$lane)), labels = 'TFBSpedia\nregions') +
  scale_x_continuous(breaks = seq(-30, 30, 10), expand = c(0, 0)) +
  guides(x = guide_axis(cap = 'both')) +
  coord_cartesian(xlim = c(-halfE - 1, halfE + 1), ylim = ylimE_reg, expand = FALSE, clip = 'off') +
  labs(x = 'Distance to rs339331 (bp)', y = NULL) + th +
  theme(axis.text.y = element_text(colour = col_TFBS[['Union']], face = 'bold'))

cell_key <- c('**Bold: prostate cancer**', sprintf('<span style="color:%s">Red: risk allele</span>', col_variant))
heightE <- c(2.3, 0.4, diff(ylimE), 0.4, max(regE$lane) + 0.2)
pE <- wrap_plots(G = legend_block(sitesE, cell_key), D = separator, L = pE_motif, T = pE_sites, C = pE_cells, E = separator,
                   R = pE_regions, S = score_note(ylimE_reg), design = 'GGG\nDDD\nLTC\nEEE\n#RS', widths = c(4.6, 9.5, 4.9),
                   heights = heightE)
HE <- 0.64 * sum(heightE) + 1.4
save_panel(pE, 'Figure4E_rs339331_TF_sites', W['E'], HE)


###############
####Figure4F low-confidence, high-importance TFBSpedia region on rs72725854 (8q24, prostate cancer)
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/20_rs72725854_lowC_highI_figure.R
#################

siteF  <- read_data('Response_Figure4B', 'Response_Figure4B_TF_site.tsv', 'Figure4F')
logoF  <- read_data('Response_Figure4B', 'Response_Figure4B_motif_logo.tsv', 'Figure4F')
regF   <- read_data('Response_Figure4B', 'Response_Figure4B_TFBSpedia_region.tsv', 'Figure4F')
featF  <- read_data('Response_Figure4B', 'Response_Figure4B_importance_features.tsv', 'Figure4F')
layerF <- read_data('Response_Figure4B', 'Response_Figure4B_importance_layers.tsv', 'Figure4F')

halfF <- 20
ylimF <- c(0, 2.5)
rowF <- 0.9
headF <- 2
xlimF <- c(-halfF - 1, halfF + 1)
blank_x <- theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), axis.text.x = element_blank())

pF_motif <- ggplot() + annotation_custom(logo_grob(logoF), xmin = 0.02, xmax = 0.5, ymin = rowF - 0.6, ymax = rowF + 0.6) +
  annotate('text', x = 0.53, y = rowF, label = logoF$motif[1], hjust = 0, size = TXT) +
  annotate('text', x = 0.02, y = headF, label = 'Motif', hjust = 0, size = TXT, fontface = 'bold') + side_panel(ylimF)

pF_site <- ggplot(siteF) + variant_line() +
  geom_rect(aes(xmin = x0 - 0.5, xmax = x1 + 0.5, ymin = rowF - 0.14, ymax = rowF + 0.14, fill = database, linetype = evidence),
            colour = '#1a1a1a', linewidth = 0.8) +
  variant_label(headF, 'rs72725854 (A/T)') + site_scales(siteF) +
  scale_y_continuous(breaks = rowF, labels = siteF$tf_symbol) +
  coord_cartesian(xlim = xlimF, ylim = ylimF, expand = FALSE, clip = 'off') +
  labs(x = NULL, y = NULL) + th + blank_x + theme(legend.position = 'none', axis.text.y = element_text(face = 'bold'))

pF_cells <- ggplot() +
  annotate('text', x = 0.02, y = rowF, label = siteF$cells, hjust = 0, size = TXT * 0.92, lineheight = 1) +
  annotate('text', x = 0.02, y = headF, label = 'Cells / tissues', hjust = 0, size = TXT, fontface = 'bold') + side_panel(ylimF)

ylimF_reg <- c(0.4, 1.6)
pF_region <- ggplot(regF) + variant_line() +
  geom_rect(aes(xmin = x0 - 0.5, xmax = x1 + 0.5, ymin = 0.62, ymax = 1.38), fill = col_TFBS[['Union']]) +
  geom_text(aes(x = (x0 + x1) / 2, y = 1, label = sprintf('C%d I%d', confidence, importance)), colour = 'white', size = TXT * 0.9,
            fontface = 'bold') +
  scale_y_continuous(breaks = 1, labels = 'TFBSpedia\nregion') +
  coord_cartesian(xlim = xlimF, ylim = ylimF_reg, expand = FALSE, clip = 'off') +
  labs(x = NULL, y = NULL) + th + blank_x + theme(axis.text.y = element_text(colour = col_TFBS[['Union']], face = 'bold'))

ylimF_imp <- c(-1.3, max(layerF$ymax) + 0.9)
headF_imp <- max(layerF$ymax) + 0.45
pF_layers <- ggplot() +
  annotate('text', x = 0.97, y = layerF$y, label = layerF$layer_label, hjust = 1, size = TXT, colour = '#1a1a1a') +
  annotate('text', x = 0.02, y = headF_imp, label = 'Importance layers', hjust = 0, size = TXT, colour = col_importance, fontface = 'bold') +
  side_panel(ylimF_imp)

pF_features <- ggplot() +
  annotate('segment', x = xlimF[1], xend = xlimF[2], y = layerF$ymin[-nrow(layerF)], yend = layerF$ymin[-nrow(layerF)],
           colour = '#d3d1c7', linewidth = 0.4) +
  variant_line() +
  geom_rect(data = featF[point == FALSE], aes(xmin = x0 - 0.5, xmax = x1 + 0.5, ymin = y - 0.3, ymax = y + 0.3), fill = col_importance) +
  geom_text(data = featF[point == FALSE], aes(x = (x0 + x1) / 2, y = y, label = feature), colour = 'white', size = TXT * 0.82,
            fontface = 'bold') +
  geom_point(data = featF[point == TRUE], aes(x = x0, y = y), shape = 23, size = 8, fill = col_importance, colour = '#1a1a1a', stroke = 0.8) +
  geom_text(data = featF[point == TRUE], aes(x = x0 - 0.9, y = y, label = label_left), hjust = 1, size = TXT * 0.76, fontface = 'bold') +
  geom_text(data = featF[point == TRUE], aes(x = x0 + 0.9, y = y, label = label_right), hjust = 0, size = TXT * 0.76, fontface = 'bold') +
  scale_y_continuous(breaks = NULL) +
  scale_x_continuous(breaks = seq(-halfF, halfF, 10), expand = c(0, 0)) +
  guides(x = guide_axis(cap = 'both')) +
  coord_cartesian(xlim = xlimF, ylim = ylimF_imp, expand = FALSE, clip = 'off') +
  labs(x = 'Distance to rs72725854 (bp)', y = NULL) + th +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

pF_score <- ggplot() +
  annotate('text', x = 0.12, y = layerF$y, label = sprintf('%+d', layerF$score), colour = col_importance, size = TXT * 1.1, fontface = 'bold') +
  annotate('text', x = 0.12, y = headF_imp, label = 'Score', colour = col_importance, size = TXT, fontface = 'bold') +
  annotate('segment', x = 0.02, xend = 0.85, y = -0.25, yend = -0.25, colour = col_importance, linewidth = 0.9) +
  annotate('text', x = 0.02, y = -0.8, label = sprintf('Importance = %d', sum(layerF$score)), hjust = 0, colour = col_importance,
           size = TXT, fontface = 'bold') + side_panel(ylimF_imp)

heightF <- c(1.7, 0.4, diff(ylimF), 0.4, 1.2, 0.4, diff(ylimF_imp))
pF <- wrap_plots(G = legend_block(siteF), D = separator, L = pF_motif, T = pF_site, C = pF_cells, E = separator, R = pF_region,
                   S = score_note(ylimF_reg), F = separator, I = pF_layers, J = pF_features, K = pF_score,
                   design = 'GGG\nDDD\nLTC\nEEE\n#RS\nFFF\nIJK', widths = c(5.2, 9.9, 3.9), heights = heightF)
HF <- 0.64 * sum(heightF) + 1.4
save_panel(pF, 'Figure4F_rs72725854_low_confidence_high_importance', W['F'], HF)


###############
####Figure4G TFBSpedia scores of ClinVar non-coding pathogenic vs benign variants
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/21_clinvar_noncoding_TFBSpedia.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer2/28_clinvar_score_raincloud.R
#################

densG <- read_data('Response_Figure4C', 'Response_Figure4C_score_density.tsv', 'Figure4G')
boxG  <- read_data('Response_Figure4C', 'Response_Figure4C_box_statistics.tsv', 'Figure4G')
testG <- read_data('Response_Figure4C', 'Response_Figure4C_wilcoxon.tsv', 'Figure4G')

posG <- data.table(score = rep(c('confidence', 'importance'), each = 2), class = rep(names(col_class), 2), x = c(1, 1.85, 3.05, 3.9))
box_width <- 0.11
cloud_gap <- 0.07
cloud_width <- 0.52
bracket_y <- 8.85
densG <- merge(densG, posG, by = c('score', 'class'))
densG[, xd := x + cloud_gap + cloud_width * density / max(density)]
cloudG <- densG[order(score_value), .(px = c(x[1] + cloud_gap, xd, x[1] + cloud_gap), py = c(score_value[1], score_value, score_value[.N])),
                by = .(score, class)]
boxG <- merge(boxG, posG, by = c('score', 'class'))
p_label <- function(p) { e <- floor(log10(p)); sprintf('italic(p) == "%s" %%*%% 10^%d', format(signif(p / 10^e, 2), nsmall = 1), e) }
testG <- merge(testG, dcast(posG, score ~ class, value.var = 'x'), by = 'score')
testG[, label := vapply(p, p_label, '')]
class_label <- boxG[score == 'confidence', setNames(sprintf('%s  (n = %s)', c('P/LP' = 'Pathogenic / likely pathogenic',
                    'B/LB' = 'Benign / likely benign')[class], formatC(n_variants, format = 'd', big.mark = ',')), class)]
for (d in list(cloudG, boxG)) set(d, j = 'class', value = factor(d$class, names(col_class)))

pG <- ggplot() +
  geom_polygon(data = cloudG, aes(px, py, fill = class, group = interaction(score, class)), alpha = 0.9) +
  geom_errorbar(data = boxG, aes(x = x, ymin = whisker_low, ymax = whisker_high), width = 0, linewidth = 0.8, colour = '#2b2b2b') +
  geom_boxplot(data = boxG, aes(x = x, ymin = whisker_low, lower = q1, middle = median, upper = q3, ymax = whisker_high, group = x),
               stat = 'identity', width = box_width, fill = 'white', colour = '#2b2b2b', linewidth = 0.8, median.linewidth = 2.2) +
  geom_segment(data = testG, aes(x = `P/LP`, xend = `B/LB`, y = bracket_y, yend = bracket_y), linewidth = 0.9) +
  geom_segment(data = testG, aes(x = `P/LP`, xend = `P/LP`, y = bracket_y, yend = bracket_y - 0.22), linewidth = 0.9) +
  geom_segment(data = testG, aes(x = `B/LB`, xend = `B/LB`, y = bracket_y, yend = bracket_y - 0.22), linewidth = 0.9) +
  geom_text(data = testG, aes(x = (`P/LP` + `B/LB`) / 2, y = bracket_y + 0.22, label = label), parse = TRUE, vjust = 0, size = TXT * 1.1) +
  scale_fill_manual(values = col_class, labels = class_label, name = NULL) +
  scale_x_continuous(breaks = posG[, mean(x), by = score]$V1, labels = c('Confidence score', 'Importance score'),
                     limits = c(min(posG$x) - 0.25, max(posG$x) + cloud_gap + cloud_width + 0.08), expand = c(0, 0)) +
  scale_y_continuous(breaks = 0:8, limits = c(-0.6, 9.85), expand = c(0, 0)) +
  labs(x = NULL, y = 'TFBSpedia score') +
  guides(fill = guide_legend(ncol = 1), y = guide_axis(cap = 'both')) + th +
  theme(axis.text.x = element_text(size = 22, face = 'bold', margin = margin(t = 8)), axis.ticks.x = element_blank(),
        axis.ticks.length = unit(6, 'pt'), panel.grid.major.y = element_line(colour = '#ebebe8', linewidth = 0.6),
        legend.position = 'top', legend.justification = 'center', legend.text = element_text(size = 22),
        legend.key.size = unit(22, 'pt'), legend.key.spacing.y = unit(6, 'pt'), plot.margin = margin(10, 16, 8, 10))
save_panel(pG, 'Figure4G_ClinVar_noncoding_score_raincloud', 9.5, 9)


###############
####Figure4 combined: [A B / C / D] beside [E / F G]
###############

panel <- function(p, t) wrap_elements(full = p) + labs(tag = t) + tag_theme
H['A'] <- HE + HF - sum(H[c('legend', 'C', 'D')]) - 1.3
left <- wrap_plots(wrap_plots(panel(pA, 'A'), panel(pB, 'B'), ncol = 2), p_legend, panel(pC, 'C'), panel(pD, 'D'), ncol = 1,
                   heights = H[c('A', 'legend', 'C', 'D')] + c(0, 0, 0.65, 0.65))
right <- wrap_plots(panel(pE, 'E'), wrap_plots(panel(pF, 'F'), panel(pG, 'G'), widths = W[c('F', 'G')]), ncol = 1, heights = c(HE, HF))
Fig4 <- wrap_plots(left, right, widths = W[c('left', 'right')])
save_panel(Fig4, 'Figure4', sum(W[c('left', 'right')]), HE + HF)
