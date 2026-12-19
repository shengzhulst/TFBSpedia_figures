options(bitmapType = "cairo")
######
######package load
######
library(data.table)
library(ggplot2)
library(ggradar)
library(patchwork)

DATA <- '/home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/paper_final_code/all_data_for_figures/'
FIG  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/figures/'
TAB  <- '/nfs/value/data1/shiting/paper_stuff/methyenrich_tables_figures/temp_tables/'
ENR  <- '/nfs/value/data1/shiting/methy_enrich_chip_WGBS_preprocessing/TFBSpedia_add_on/enrichment_score/'

col_db  <- c(ENCODE_footprint = '#ACD793', Factorbook = '#FEFFD2', Intersection = '#0D92F4', RegulomeDB = '#5E9F5F',
             UM = '#FF7D29', UniBind = '#FFC96F', Union = '#8B5DFF')
db_name <- c(conserve = 'Intersection', ENCODE_footprint = 'ENCODE_footprint', factorbook = 'Factorbook', regulomeDB = 'RegulomeDB',
             UM = 'UM', Unibind = 'UniBind', Union = 'Union')
evaluation_name <- c(cCREs = 'cCREs', enhancer = 'Enhancers', H3K27ac = 'H3K27ac', H3K4me1 = 'H3K4me1', H3K4me3 = 'H3K4me3', Promoters = 'Promoters',
                     rE2G = 'rE2G', Cookbook_chip_seq = 'Codebook\nChIP', GHT_SELEX = 'Codebook\nGHT', TE = 'TE',
                     Blacklist = 'Blacklist', GWAS = 'GWAS', variance_CpGs = 'Variable CpGs', eQTLs = 'eQTLs')
large_values <- evaluation_name[1:10]
small_values <- evaluation_name[11:14]
col_blacklist <- '#D7191C'

BASE <- 34
th <- theme_classic(base_size = BASE) +
  theme(axis.text = element_text(colour = '#1a1a1a', size = 30), axis.title = element_text(size = 32), axis.title.y = element_blank(),
        axis.line = element_line(linewidth = 1), axis.ticks = element_line(linewidth = 1),
        plot.title = element_text(hjust = 0.5, size = 38, face = 'bold'), legend.position = 'none', plot.margin = margin(30, 30, 30, 20))
pt <- function(x) x / .pt

save_panel <- function(p, name, w, h) {
  ggsave(paste0(FIG, name, '.pdf'), p, width = w, height = h, device = cairo_pdf, bg = 'white')
  ggsave(paste0(FIG, name, '.png'), p, width = w, height = h, dpi = 300, bg = 'white')
}
save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}

##single bp overlap of every database with every evaluation set (compare_with_evaluation_matrix/summary_comparisons.R and enrichment_score/single_bp_enrichment_score.R)
overlap <- fread(paste0(TAB, 'new_TFBS_overlap_proportion.csv'))[!grepl('Union_long', source)]
overlap[, `:=`(source = db_name[source], evaluation = evaluation_name[sub('eQTLsr', 'eQTLs', evaluation)])]
odds <- fread(paste0(ENR, 'single_bp_enrichment_score_genome_bg.csv'))
odds[, `:=`(source = sub('Unibind', 'UniBind', source), evaluation = evaluation_name[sub('^Cookbook$', 'Cookbook_chip_seq', evaluation)])]
value <- rbind(melt(overlap[, .(evaluation, source, dice = Dice_coefficience, coverage = sensitivity, recall = specificity)],
                    id.vars = c('evaluation', 'source'), variable.name = 'metric'),
               odds[, .(evaluation, source, metric = 'odds', value = odds_ratio)])
stopifnot(!anyNA(value), value[, .N, by = metric]$N == 7 * 14)

##rank of every evaluation set across the databases, Blacklist ranked in the opposite direction, summed over the 14 evaluation sets
value[, rank := frank(if (evaluation[1] == 'Blacklist') -value else value, ties.method = 'average'), by = .(metric, evaluation)]
rank_sum <- value[, .(rank_sum = sum(rank)), by = .(metric, source)]

##scaled radar: small proportions multiplied to share one axis, Blacklist reversed so that outwards is better on every axis
scale_factor <- rbind(data.table(metric = 'dice', evaluation = small_values, factor = c(100, 1000, 100, 100)),
                      data.table(metric = 'coverage', evaluation = small_values, factor = c(10, 1, 1, 1)),
                      data.table(metric = 'recall', evaluation = small_values, factor = c(100, 1000, 100, 100)),
                      data.table(metric = 'odds', evaluation = small_values, factor = 1))
odds_max <- value[metric == 'odds', .(large = max(value[evaluation %in% large_values]), small = max(value[evaluation %in% small_values]))]
panel_set <- list(dice     = list(tag = 'A', title = 'Dice coefficient',    large_max = 0.5, large_lab = c('0', '', '50%'), small_max = 1, small_lab = c('0', '50%', '100%')),
                  coverage = list(tag = 'B', title = 'Biological coverage', large_max = 1, large_lab = c('0', '50%', '100%'), small_max = 0.5, small_lab = c('0', '', '50%')),
                  recall   = list(tag = 'C', title = 'Functional recall',   large_max = 0.5, large_lab = c('0', '', '50%'), small_max = 0.5, small_lab = c('0', '', '50%')),
                  odds     = list(tag = 'D', title = 'Odds ratio',          large_max = odds_max$large * 1.1, large_lab = c('0', '', round(odds_max$large)),
                                  small_max = odds_max$small * 1.1, small_lab = c('0', '', round(odds_max$small))))
scaled <- merge(value[evaluation %in% small_values], scale_factor, by = c('metric', 'evaluation'))
scaled[, axis_max := sapply(panel_set[as.character(metric)], `[[`, 'small_max')]
scaled[, scaled_value := value * factor]
scaled[evaluation == 'Blacklist', scaled_value := ifelse(metric == 'odds', axis_max * (1 - value), axis_max - scaled_value)]
stopifnot(scaled$scaled_value >= 0)
scaled[evaluation == 'Blacklist', evaluation := 'Blacklist (reversed)']

wide <- function(d, m, levels, v = 'value') {
  d <- dcast(d[metric == m & evaluation %in% levels], source ~ factor(evaluation, levels), value.var = v)
  as.data.frame(d)
}
radar <- function(d, gmax, labs, title) {
  p <- ggradar(d, grid.min = 0, grid.mid = gmax / 2, grid.max = gmax, values.radar = labs, group.point.size = 5, group.line.width = 1.8,
               font.radar = 'sans', axis.label.size = pt(28), grid.label.size = pt(24), plot.extent.x.sf = 1.3, plot.extent.y.sf = 1.25) +
    scale_colour_manual(values = col_db) + ggtitle(title) +
    theme(legend.position = 'none', plot.title = element_text(hjust = 0.5, size = 38, face = 'bold'), plot.margin = margin(4, 4, 4, 4))
  for (l in p$layers) if (inherits(l$geom, 'GeomText')) l$aes_params$lineheight <- 0.85
  p
}
##a radar keeps its square shape, wrapped so that it fills its cell of the layout
fill_cell <- function(p) wrap_elements(full = p)
##ggradar draws all axis labels in one colour: the Blacklist label is taken out of its text layer and drawn again in red
red_blacklist <- function(p) {
  for (l in p$layers) {
    d <- l$data
    if (inherits(l$geom, 'GeomText') && is.data.frame(d) && 'text' %in% names(d) && any(grepl('Blacklist', d$text))) {
      hit <- grepl('Blacklist', d$text)
      par <- modifyList(l$aes_params, list(colour = col_blacklist, fontface = 'bold', lineheight = 0.9))
      p <- p + do.call(geom_text, c(list(data = d[hit, , drop = FALSE], mapping = aes(x = x, y = y, label = text), inherit.aes = FALSE), par))
      l$data <- d[!hit, , drop = FALSE]
    }
  }
  p
}
rank_bar <- function(m) {
  d <- rank_sum[metric == m][order(rank_sum)]
  ggplot(d, aes(rank_sum, factor(source, source), fill = source)) +
    geom_col(colour = '#1a1a1a', linewidth = 0.8, width = 0.72) +
    scale_fill_manual(values = col_db) +
    scale_x_continuous(n.breaks = 4, expand = expansion(mult = c(0, 0.08))) +
    labs(x = 'Rank sum', title = 'Rank sum') + th
}

##panel sizes (inches) in the combined figure
W <- c(radar = 11, scaled = 11, rank = 6.5)
H <- c(legend = 1.3, row = 7.6)


###############
####Figure3A-D radar, scaled radar and rank sum of the Dice coefficient, biological coverage, functional recall and odds ratio
###############

p3 <- lapply(names(panel_set), function(m) {
  s <- panel_set[[m]]
  panel <- paste0('Figure3', s$tag)
  save_data(value[metric == m & evaluation %in% large_values, .(evaluation = gsub('\n', ' ', evaluation), source, value)], panel, paste0(panel, '_', m, '_radar.tsv'))
  save_data(scaled[metric == m, .(evaluation = gsub('\n', ' ', evaluation), source, value, scale_factor = factor, axis_max, scaled_value)], panel, paste0(panel, '_', m, '_scaled_radar.tsv'))
  save_data(rank_sum[metric == m, .(source, rank_sum)][order(-rank_sum)], panel, paste0(panel, '_', m, '_rank_sum.tsv'))

  p <- wrap_plots(fill_cell(radar(wide(value, m, large_values), s$large_max, s$large_lab, s$title)),
                  fill_cell(red_blacklist(radar(wide(scaled, m, c('Blacklist (reversed)', small_values[-1]), 'scaled_value'), s$small_max, s$small_lab, paste('Scaled', tolower(s$title))))),
                  rank_bar(m), widths = W)
  save_panel(p, paste0(panel, '_', m), sum(W), H['row'])
  p
})


###############
####Figure3 combined
###############

db <- data.table(source = names(col_db))[, x := cumsum(shift(nchar(source) * 0.3 + 1.2, fill = 0))]
p_legend <- ggplot(db, aes(x, 0)) +
  geom_point(aes(fill = source), shape = 22, size = 14, stroke = 0.6, show.legend = FALSE) +
  geom_text(aes(x + 0.45, label = source), hjust = 0, size = pt(BASE)) +
  scale_fill_manual(values = col_db) +
  coord_cartesian(xlim = (max(db$x) + 1.6) / 2 + c(-14, 14), ylim = c(-1, 1), expand = FALSE) +
  theme_void()

panel <- function(p) wrap_elements(full = p) + theme(plot.tag = element_text(size = 50, face = 'bold'))
Fig3 <- wrap_plots(c(list(p_legend), lapply(p3, panel)), ncol = 1, heights = c(H['legend'], rep(H['row'], 4))) +
  plot_annotation(tag_levels = list(c('', 'A', 'B', 'C', 'D')))
save_panel(Fig3, 'Figure3', sum(W), H['legend'] + 4 * H['row'] + 1)
