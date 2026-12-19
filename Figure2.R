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
ENR  <- '/nfs/value/data1/shiting/methy_enrich_chip_WGBS_preprocessing/TFBSpedia_add_on/enrichment_score/'

col_db   <- c(ENCODE_footprint = '#ACD793', Factorbook = '#FEFFD2', Intersection = '#0D92F4', RegulomeDB = '#5E9F5F',
              UM = '#FF7D29', UniBind = '#FFC96F', Union = '#8B5DFF')
db_name  <- c(conserve = 'Intersection', ENCODE_footprint = 'ENCODE_footprint', factorbook = 'Factorbook', regulomeDB = 'RegulomeDB',
              UM = 'UM', Unibind = 'UniBind', Union = 'Union')
col_anno <- c(long = '#93c47d', short = '#f6b26b', anomalous = '#ff3e3e', title = '#e91e63')
col_bl   <- c('% of ENCODE blacklist overlapped' = '#f6b26a', '% of TFBS overlapped' = '#ff3e3e')

BASE <- 38
th <- theme_minimal(base_size = BASE) +
  theme(axis.text = element_text(colour = '#1a1a1a', size = 32), axis.title = element_text(size = BASE),
        strip.text = element_text(face = 'bold', size = BASE), plot.title = element_text(face = 'bold', size = BASE, hjust = 0.5),
        panel.grid.minor = element_blank(), legend.title = element_blank(), legend.text = element_text(size = 32),
        plot.margin = margin(8, 12, 8, 12))
no_x <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(), panel.grid.major.x = element_blank())
pt <- function(x) x / .pt

save_panel <- function(p, name, w, h) {
  ggsave(paste0(FIG, name, '.pdf'), p, width = w, height = h, device = cairo_pdf, bg = 'white', limitsize = FALSE)
  ggsave(paste0(FIG, name, '.png'), p, width = w, height = h, dpi = 300, bg = 'white', limitsize = FALSE)
}
save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}

##overlap tables of the compare_with_*.R scripts: functional recall = proportion of TFBS overlapped, biological coverage = proportion of annotation overlapped
read_overlap <- function(file, annotation = NULL) {
  d <- fread(paste0(TAB, file))[source != 'Union_long']
  setnames(d, grep('^Proportion_(?!TFBS)', names(d), value = TRUE, perl = TRUE), 'biological_coverage')
  setnames(d, 'Proportion_TFBS_overlap', 'functional_recall')
  if (is.null(annotation)) setnames(d, 1, 'annotation') else d[, annotation := annotation]
  d[, .(annotation, source = db_name[source], functional_recall, biological_coverage)]
}

##bars sorted from low to high inside each annotation
bar_plot <- function(d, value, ylab, strip) {
  d <- copy(d)[, v := get(value)][order(annotation, v)]
  d[, digits := ifelse(max(v) < 0.05, 3, 2), by = annotation]
  d[, key := factor(paste(annotation, source), levels = paste(annotation, source))]
  ggplot(d, aes(key, v, fill = source)) +
    geom_col(width = 0.9, show.legend = FALSE) +
    geom_text(aes(label = sprintf(paste0('%.', digits, 'f'), v), size = pt(ifelse(digits == 3, 18, 22))), vjust = -0.4) +
    scale_size_identity() +
    facet_wrap(~annotation, scales = 'free', nrow = 1) +
    scale_fill_manual(values = col_db) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(y = ylab) +
    th + no_x + theme(strip.text = element_text(size = strip), plot.margin = margin(8, 12, 22, 12))
}
recall_coverage <- function(d, strip = BASE) bar_plot(d, 'functional_recall', 'Functional recall', strip) / bar_plot(d, 'biological_coverage', 'Biological coverage', strip)

boxes <- function(d) list(
  geom_rect(data = d, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, colour = colour), fill = NA, linewidth = 1.6),
  geom_text(data = d, aes((xmin + xmax) / 2, (ymin + ymax) / 2, label = label, size = size, fontface = face), lineheight = 0.95),
  scale_colour_identity(), scale_size_identity())
##one unit is one inch: the panel is 1 inch narrower and 0.3 inch lower than the canvas
schematic <- function(w, h) list(coord_cartesian(xlim = c(0, w - 1), ylim = c(0, h - 0.3), expand = FALSE, clip = 'off'), theme_void(),
                                 theme(plot.margin = margin(0.15, 0.15, 0.15, 0.85, 'in')))

##panel sizes (inches) in the combined figure
W <- c(A = 22, B = 20, C = 21, D = 21, E = 28, F = 14, G = 13, H = 9, I = 20)
H <- c(A = 7, C = 14, legend = 1.4, E = 14, G = 17)


###############
####Figure2A Union and Intersection TFBS sets
###############

example_table <- function(top, rows, colour) {
  w <- c(1.1, 4.45, 1.55, 2.1)
  d <- as.data.table(expand.grid(col = 1:4, row = 1:4))
  d[, `:=`(xmin = 11.3 + c(0, cumsum(w))[col], xmax = 11.3 + cumsum(w)[col], ymax = top - 0.72 * (row - 1), ymin = top - 0.72 * row,
           label = unlist(rows), colour = colour, size = pt(36), face = 'plain')]
}
Fig2A <- rbind(
  cbind(set = 'Union', example_table(6.35, list(c('TF', 'position', 'Cell', 'Source'), c('TF1', 'Chr1:1020-1030', 'A549', 'UM'),
                                                c('TF2', 'Chr6:3024-3050', 'K562', 'UniBind'), rep('...', 4)), '#9c27b0')),
  cbind(set = 'Intersection', example_table(3.2, list(c('TF', 'position', 'Cell', 'Source'), c('TF1', 'Chr1:1020-1030', 'A549', 'UM'),
                                                       c('TF2', 'Chr1:1020-1030', 'K562', 'UniBind'), rep('...', 4)), '#1a1aff')))
save_data(Fig2A[, .(set, row, col, label)], 'Figure2A', 'Figure2A_union_intersection_example.tsv')

frames <- data.table(xmin = c(0.15, 6.35), xmax = c(5.35, 20.9), ymin = c(0.9, 0.1), ymax = c(5.8, 6.6), label = '', colour = 'black', size = 1, face = 'plain')
titles <- data.table(x = c(2.75, 8.83, 8.83), y = c(5.15, 4.91, 1.76), label = c('Sources', 'Union\nTFBS', 'Intersection:\nA TFBS\nappears >1\ndatabase'))
sources <- data.table(x = 2.75, y = seq(4.35, 1.5, length.out = 5), label = c('UM', 'UniBind', 'Factorbook', 'ENCODE footprint', 'RegulomeDB'))

pA <- ggplot() +
  boxes(rbind(frames, Fig2A[, names(frames), with = FALSE])) +
  geom_text(data = titles, aes(x, y, label = label), size = pt(38), fontface = 'bold', lineheight = 0.95) +
  geom_text(data = sources, aes(x, y, label = label), size = pt(36)) +
  annotate('segment', x = 5.45, xend = 6.25, y = 3.35, yend = 3.35, linewidth = 1.6, arrow = arrow(length = unit(0.3, 'in'), type = 'closed')) +
  schematic(W['A'], H['A'])
save_panel(pA, 'Figure2A_union_intersection', W['A'], H['A'])


###############
####Figure2B annotations for TFBS database evaluation
###############

Fig2B <- data.table(
  label = c('Annotated\nregulatory elements\n(Enhancers or Promoters)', 'ENCODE\ncCREs', 'Histone\nmodifications', 'TE\nelements',
            'ENCODE\nblacklist', 'GWAS\nCatalog', 'Tissue\neQTLs', 'Variable CpGs\nacross tissues', 'New\nindependent\ndatabase'),
  type = c('long', 'long', 'long', 'long', 'anomalous', 'short', 'short', 'short', 'long'),
  row = c(1, 1, 1, 1, 2, 2, 2, 2, 2),
  width = c(7.9, 3, 4.5, 3.2, 3.3, 3.1, 2.9, 4.9, 4.4))
save_data(Fig2B[, .(annotation = gsub('\n', ' ', label), type)], 'Figure2B', 'Figure2B_evaluation_annotations.tsv')

Fig2B[, `:=`(xmax = 0.2 + cumsum(width), ymin = c(3.25, 1.15)[row], ymax = c(5.2, 3.1)[row]), by = row]
Fig2B[, `:=`(xmin = xmax - width + 0.1, colour = col_anno[type], size = pt(36), face = 'bold')]
header <- data.table(xmin = 0.3, xmax = 18.8, ymin = 5.4, ymax = 6.5, label = 'Annotations for TFBS database evaluation', colour = col_anno['title'], size = pt(40), face = 'bold')
key <- data.table(xmin = c(0.3, 6.2, 12.4), ymin = 0.15, ymax = 0.85, label = '', colour = col_anno[c('long', 'short', 'anomalous')], size = 1, face = 'plain',
                  text = c('long annotations', 'short annotations', 'anomalous annotations'))[, xmax := xmin + 0.7]

pB <- ggplot() +
  boxes(rbind(header, Fig2B[, names(header), with = FALSE], key[, names(header), with = FALSE])) +
  geom_text(data = key, aes(xmax + 0.2, (ymin + ymax) / 2, label = text), hjust = 0, size = pt(28), fontface = 'bold') +
  schematic(W['B'], H['A'])
save_panel(pB, 'Figure2B_evaluation_annotations', W['B'], H['A'])


###############
####Figure2C annotated regulatory elements
###############

Fig2C <- read_overlap('TFBS_enhancer_promoters_overlap_proportion.csv')
Fig2C[, annotation := factor(annotation, levels = c('enhancer.hg38', 'Promoters.hg38', 'rE2Gene'), labels = c('Enhancers', 'Promoters', 'rE2G'))]
save_data(Fig2C, 'Figure2C', 'Figure2C_regulatory_elements.tsv')

pC <- recall_coverage(Fig2C)
save_panel(pC, 'Figure2C_regulatory_elements', W['C'], H['C'])


###############
####Figure2D histone modifications
###############

Fig2D <- read_overlap('TFBS_histone_overlap_proportion.csv')
save_data(Fig2D, 'Figure2D', 'Figure2D_histone_modifications.tsv')

pD <- recall_coverage(Fig2D)
save_panel(pD, 'Figure2D_histone_modifications', W['D'], H['C'])


###############
####Figure2E TE, variable CpGs, GWAS and cCREs
###############

Fig2E <- rbind(read_overlap('Proportion_TFBS_overlap_TE_hg38.csv', 'TE'),
               read_overlap('TFBS_variance_CpGs_overlap_proportion.csv', 'Variable CpGs'),
               read_overlap('TFBS_GWAS_overlap_proportion.csv', 'GWAS'),
               read_overlap('Proportion_TFBS_overlap_cCREs_hg38.csv', 'cCREs'))
Fig2E[, annotation := factor(annotation, levels = unique(annotation))]
save_data(Fig2E, 'Figure2E', 'Figure2E_TE_CpGs_GWAS_cCREs.tsv')

pE <- recall_coverage(Fig2E)
save_panel(pE, 'Figure2E_TE_CpGs_GWAS_cCREs', W['E'], H['E'])


###############
####Figure2F independent Codebook TFBS database
###############

Fig2F <- read_overlap('TFBS_new_sources_overlap_proportion.csv')
Fig2F[, annotation := factor(annotation, levels = c('Cookbook_chip_seq', 'Cookbook_GHT_SELEX'), labels = c('Codebook ChIP-seq', 'Codebook GHT-SELEX'))]
save_data(Fig2F, 'Figure2F', 'Figure2F_codebook.tsv')

pF <- recall_coverage(Fig2F, strip = 31)
save_panel(pF, 'Figure2F_codebook', W['F'], H['E'])


###############
####Figure2G eQTL across GTEx 50 tissues
###############

Fig2G <- fread(paste0(TAB, 'TFBS_eQTL_tissue_overlap_proportion.csv'))[source != 'Union_long']
Fig2G <- Fig2G[, .(tissue = Tissue, source = db_name[source], functional_recall = Proportion_TFBS_overlap, biological_coverage = Proportion_eQTL_overlap)]
save_data(Fig2G, 'Figure2G', 'Figure2G_eQTL_GTEx_tissues.tsv')

##databases with a similar biological coverage share one piece of the broken y axis
Fig2G[, band := factor(fcase(source == 'Union', 1, source %in% c('Factorbook', 'Intersection', 'RegulomeDB'), 2, source %in% c('UM', 'UniBind'), 3, default = 4))]
Fig2G[, source := factor(source, levels = names(col_db))]
raincloud <- function(value, ylab) {
  half <- Fig2G[, {d <- density(get(value), adjust = 0.5, from = min(get(value)), to = max(get(value)))
                   .(y = d$x, xmin = as.integer(source) + 0.14, xmax = as.integer(source) + 0.14 + 0.5 * d$y / max(d$y))}, by = .(source, band)]
  ggplot(Fig2G, aes(source, get(value), fill = source)) +
    geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.8) +
    geom_ribbon(data = half, aes(y = y, xmin = xmin, xmax = xmax, x = NULL), orientation = 'y') +
    geom_jitter(width = 0.05, alpha = 0.3, size = 1.8) +
    scale_fill_manual(values = col_db, guide = 'none') +
    labs(x = NULL, y = ylab) +
    theme_classic(base_size = BASE) +
    theme(axis.text = element_text(colour = '#1a1a1a', size = 30), axis.title = element_text(size = 32), axis.line = element_line(linewidth = 1), axis.ticks = element_line(linewidth = 1),
          plot.title = element_text(face = 'bold', size = BASE, hjust = 0.5), strip.text = element_blank(), panel.spacing = unit(0.35, 'in'))
}
pG <- raincloud('functional_recall', 'Functional recall') + labs(title = 'eQTL across GTEx 50 tissues') +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  raincloud('biological_coverage', 'Biological coverage') + facet_grid(band ~ ., scales = 'free_y') +
  scale_y_continuous(breaks = scales::breaks_pretty(3)) + theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
  plot_layout(ncol = 1, heights = c(1.3, 3))
save_panel(pG, 'Figure2G_eQTL_GTEx_tissues', W['G'], H['G'])


###############
####Figure2H ENCODE blacklist
###############

Fig2H <- fread(paste0(TAB, 'Proportion_TFBS_overlap_blacklist.csv'))[source != 'Union_long']
Fig2H <- Fig2H[, .(source = db_name[source], TFBS_overlapped = Proportion_TFBS_overlap, blacklist_overlapped = Proportion_blacklist_overlap)]
save_data(Fig2H, 'Figure2H', 'Figure2H_ENCODE_blacklist.tsv')

##the TFBS proportion is drawn to the left on a 70 times enlarged scale
TFBS_SCALE <- 70
bl <- rbind(Fig2H[, .(source, type = names(col_bl)[1], value = blacklist_overlapped, x = blacklist_overlapped, text_x = blacklist_overlapped / 2, hjust = 0.5)],
            Fig2H[, .(source, type = names(col_bl)[2], value = TFBS_overlapped, x = -TFBS_overlapped * TFBS_SCALE, text_x = -TFBS_overlapped * TFBS_SCALE - 0.015, hjust = 1)])
pH <- ggplot(bl, aes(x, source, fill = type)) +
  geom_col(width = 0.7) +
  geom_text(aes(text_x, label = sprintf('%.2f%%', 100 * value), hjust = hjust), size = pt(26), fontface = 'bold') +
  scale_fill_manual(values = col_bl, guide = guide_legend(nrow = 2)) +
  scale_x_continuous(expand = expansion(mult = c(0.42, 0.02))) +
  labs(x = NULL, y = NULL) +
  th + theme(axis.text.x = element_blank(), panel.grid = element_blank(), legend.position = 'bottom', legend.justification = 'right',
             legend.key.size = unit(1.4, 'lines'))
save_panel(pH, 'Figure2H_ENCODE_blacklist', W['H'], H['G'])


###############
####Figure2I biological coverage and odds ratio of 20bp tiles, whole genome background
###############

evaluation_name <- c(enhancer = 'Enhancers', Promoters = 'Promoters', rE2G = 'rE2G', H3K27ac = 'H3K27ac', H3K4me1 = 'H3K4me1', H3K4me3 = 'H3K4me3',
                     cCREs = 'cCREs', GWAS = 'GWAS', eQTLs = 'Mean eQTL', TE = 'TE', variance_CpGs = 'Variable CpGs',
                     Cookbook = 'Codebook ChIP-seq', GHT_SELEX = 'Codebook GHT-SELEX')
Fig2I <- fread(paste0(ENR, 'regional_20bp_tile_enrichment_score_genome_bg.csv'))[evaluation != 'Blacklist']
Fig2I <- Fig2I[, .(evaluation = factor(evaluation_name[evaluation], levels = evaluation_name), source = sub('Unibind', 'UniBind', source), biological_coverage = sensitivity,
                   odds_ratio, log10_odds_ratio = log10(odds_ratio))][order(evaluation)]
save_data(Fig2I, 'Figure2I', 'Figure2I_coverage_odds_ratio.tsv')

num <- function(x) sub('\\.?0+$', '', sprintf('%.2f', x))
##at most three ticks so the labels of neighbouring panels do not touch
few_breaks <- function(l) {
  b <- pretty(l, 4)
  b <- b[b >= l[1] & b <= l[2]]
  if (length(b) > 3) b[seq(1, length(b), 2)] else b
}
odds_row <- function(evaluations, xlab = NULL) {
  ggplot(Fig2I[evaluation %in% evaluations], aes(biological_coverage, log10_odds_ratio, fill = source)) +
    geom_hline(yintercept = 0, linetype = 'dashed', colour = 'grey50', linewidth = 1) +
    geom_point(size = 9, shape = 21, stroke = 0.8, show.legend = FALSE) +
    facet_wrap(~evaluation, scales = 'free', nrow = 1, labeller = label_wrap_gen(12)) +
    scale_fill_manual(values = col_db) +
    scale_x_continuous(breaks = few_breaks, labels = num, expand = expansion(mult = 0.12)) +
    scale_y_continuous(breaks = scales::breaks_pretty(3), labels = num, expand = expansion(mult = 0.12)) +
    labs(x = xlab, y = expression(log[10](Odds ~ ratio))) +
    theme_bw(base_size = BASE) +
    theme(axis.text = element_text(colour = '#1a1a1a', size = 28), axis.title = element_text(size = BASE), panel.grid.minor = element_blank(),
          strip.text = element_text(face = 'bold', size = 27, lineheight = 0.9), strip.background = element_rect(fill = 'grey90', colour = NA),
          panel.spacing = unit(0.25, 'in'), plot.margin = margin(8, 16, 8, 12))
}
pI <- odds_row(evaluation_name[1:4]) / odds_row(evaluation_name[5:8]) / odds_row(evaluation_name[9:13], 'Biological coverage')
save_panel(pI, 'Figure2I_coverage_odds_ratio', W['I'], H['G'])


###############
####Figure2 combined
###############

db <- data.table(source = names(col_db))[, x := cumsum(shift(nchar(source) * 0.36 + 1.5, fill = 0))]
p_legend <- ggplot(db, aes(x, 0)) +
  geom_point(aes(fill = source), shape = 22, size = 16, stroke = 0.6, show.legend = FALSE) +
  geom_text(aes(x + 0.5, label = source), hjust = 0, size = pt(BASE)) +
  annotate('text', x = -0.7, y = 0, label = 'Databases', hjust = 1, size = pt(BASE), fontface = 'bold') +
  scale_fill_manual(values = col_db) +
  coord_cartesian(xlim = (max(db$x) - 1.5) / 2 + c(-21, 21), ylim = c(-1, 1), expand = FALSE) +
  theme_void()

panel <- function(p) wrap_elements(full = p) + theme(plot.tag = element_text(size = 56, face = 'bold'))
panel_row <- function(p, k) wrap_plots(lapply(p, panel), widths = W[k])
Fig2 <- wrap_plots(panel_row(list(pA, pB), c('A', 'B')),
                   panel_row(list(pC, pD), c('C', 'D')),
                   p_legend,
                   panel_row(list(pE, pF), c('E', 'F')),
                   panel_row(list(pG, pH, pI), c('G', 'H', 'I')),
                   ncol = 1, heights = H) +
  plot_annotation(tag_levels = list(c('A', 'B', 'C', 'D', '', 'E', 'F', 'G', 'H', 'I')))
save_panel(Fig2, 'Figure2', 42, sum(H) + 2.5)
