options(bitmapType = "cairo")
######
######package load
######
library(data.table)
library(ggplot2)
library(patchwork)
library(systemfonts)

DATA <- '/home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/paper_final_code/all_data_for_figures/'
FIG  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/figures/'
TAB  <- '/nfs/value/data1/shiting/paper_stuff/TFBS_database_tables_figures/'
REV  <- '/nfs/value/data1/shiting/paper_stuff/TFBS_database_tables_figures/revision/revision_figures/'

col_method  <- c(FIMO = 'red', Homer2 = 'blue', TOBIAS = 'blue')
col_band    <- c(below = '#BFC5CC', above = '#3D5A80')
col_band_txt <- c(below = '#6B727A', above = '#3D5A80')
col_venn    <- c(UM = '#FF7D29', DHS = '#3d5a80')
col_pioneer <- c(Pioneer = '#c2410c', Other = '#a3a29c')
col_cat     <- c('C2H2 zinc finger' = '#1f3b73', 'Lineage TF' = '#b45309', 'Unknown' = '#8a8984')

TXT <- 11
th <- theme_classic(base_size = 38) +
  theme(axis.text = element_text(colour = '#1a1a1a', size = 33), axis.title = element_text(size = 38),
        axis.line = element_line(linewidth = 1.1), axis.ticks = element_line(linewidth = 1.1),
        plot.title = element_text(face = 'bold', size = 38, hjust = 0.5),
        legend.title = element_blank(), legend.text = element_text(size = 33), legend.key.size = unit(1.5, 'lines'),
        legend.background = element_blank(), plot.margin = margin(12, 16, 12, 12), plot.tag = element_text(size = 46, face = 'bold'))
legend_topleft <- theme(legend.position = 'inside', legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1))

save_panel <- function(p, name, w, h) {
  ggsave(paste0(FIG, name, '.pdf'), p, width = w, height = h, device = cairo_pdf)
  ggsave(paste0(FIG, name, '.png'), p, width = w, height = h, dpi = 300)
}
save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}
pct <- function(x) paste0(round(100 * x), '%')
##histogram bins of the original panels (ggplot2 < 3.5 default): width = range / (bins - 1), centred on multiples of the width
bin_width <- function(x, bins) diff(range(x)) / (bins - 1)

##panel sizes (inches) in the combined figure on the 28 x 24 inch canvas of FigureS2: A beside [B C / D], then [E / F] beside G
W <- c(A = 9.5, B = 9.25, C = 9.25, D = 18.5, E = 9, F = 9, G = 19)
H <- c(A = 12, B = 5.75, C = 5.75, D = 6.25, E = 6.25, F = 5.75, G = 12)


###############
####FigureS1A UM filtering steps
###############

FigS1A <- data.table(step = c('1.', '2.', '1)', '2)'), level = c(1, 1, 2, 2),
  text = c('Keep the TF has DNA binding activity based on UniProt.',
           'Keep the TF with results from different sources have similar TFBSs prediction results.',
           'TFs with more than 1000 predicted binding sites across Homer2, FIMO, TOBIAS predictions.',
           'TFs with max coverage similarity larger than 0.1.'))
save_data(FigS1A, 'FigureS1A', 'FigureS1A_UM_filtering_steps.tsv')

##wrap each step to the text width of the box using the font metrics
SIZE_A <- TXT * 1.3
wrap_in <- function(s, inch) {
  out <- character(); cur <- ''
  for (w in strsplit(s, ' ')[[1]]) {
    cand <- trimws(paste(cur, w))
    if (nzchar(cur) && string_width(cand, family = 'sans', size = SIZE_A * .pt) / 72 > inch) { out <- c(out, cur); cur <- w } else cur <- cand
  }
  c(out, cur)
}
NUM_X <- c(0.025, 0.12); TXT_DX <- 0.095
text_w <- unname(W['A'] - 0.4) * (0.96 - NUM_X - TXT_DX)
lines_A <- FigS1A[, .(txt = wrap_in(text, text_w[level])), by = .(step, level)]
lines_A[, num := ifelse(seq_len(.N) == 1, step, ''), by = step]
lines_A[, `:=`(x = NUM_X[level], y = -(seq_len(.N) + 0.3 * (rleid(step) - 1)))]
lines_A
pS1A <- ggplot(lines_A) +
  annotate('text', x = 0.5, y = 0.15, label = 'UM Filtering steps', fontface = 'bold', size = TXT * 1.5, vjust = 0) +
  geom_text(aes(x, y, label = num), hjust = 0, size = SIZE_A) +
  geom_text(aes(x + TXT_DX, y, label = txt), hjust = 0, size = SIZE_A) +
  coord_cartesian(xlim = c(0, 1), ylim = c(min(lines_A$y) - 0.6, 1.45), expand = FALSE) +
  theme_void() +
  theme(panel.border = element_rect(colour = '#1a1a1a', fill = NA, linewidth = 1.4),
        plot.margin = margin(12, 16, 12, 12), plot.tag = element_text(size = 46, face = 'bold'))
save_panel(pS1A, 'FigureS1A_UM_filtering_steps', W['A'], H['A'])


###############
####FigureS1B number of TFBSs per TF-cell line pair, FIMO vs Homer2
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/code_to_make_published_paper_figures_tables/Supplementarytable3_compare_inner_sources.R
#################

##TF-cell line pairs with < 1,000 TFBSs from both methods removed (step 2.1)
n_tfbs <- function(f, m) {
  d <- fread(paste0(TAB, 'temp_tables/', f))[!(V2 < 1000 & V3 < 1000), .(TF_cell = V1, FIMO = V2, V3)]
  setnames(d, 'V3', m)
  d <- melt(d, id.vars = 'TF_cell', variable.name = 'method', value.name = 'n_TFBS')
  d[, log10_n_TFBS := log10(n_TFBS)]
}
tfbs_hist <- function(d, title) {
  w <- bin_width(d$log10_n_TFBS, 30)
  ggplot(d, aes(log10_n_TFBS, fill = method, colour = method)) +
    geom_histogram(binwidth = w, boundary = w / 2, position = 'identity', alpha = 0.3, colour = NA) +
    geom_step(stat = 'bin', binwidth = w, boundary = w / 2, direction = 'mid', linewidth = 0.9) +
    scale_fill_manual(values = col_method) +
    scale_colour_manual(values = col_method) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = 'log10 number of TFBSs', y = 'TF–cell\nline pairs', title = title) + th + legend_topleft
}

FigS1B <- n_tfbs('fimo_homer_overlap.csv', 'Homer2')
FigS1B[, .N, by = method]
save_data(FigS1B, 'FigureS1B', 'FigureS1B_FIMO_Homer2_number_of_TFBS.tsv')

pS1B <- tfbs_hist(FigS1B, 'FIMO vs Homer2')
save_panel(pS1B, 'FigureS1B_FIMO_Homer2_number_of_TFBS', W['B'], H['B'])


###############
####FigureS1C number of TFBSs per TF-cell line pair, FIMO vs TOBIAS
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/code_to_make_published_paper_figures_tables/Supplementarytable3_compare_inner_sources.R
#################

FigS1C <- n_tfbs('fimo_TOBIAS_overlap.csv', 'TOBIAS')
FigS1C[, .N, by = method]
save_data(FigS1C, 'FigureS1C', 'FigureS1C_FIMO_TOBIAS_number_of_TFBS.tsv')

pS1C <- tfbs_hist(FigS1C, 'FIMO vs TOBIAS')
save_panel(pS1C, 'FigureS1C_FIMO_TOBIAS_number_of_TFBS', W['C'], H['C'])


###############
####FigureS1D max coverage similarity of every TF-cell line pair tested by the 0.1 cut-off
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/code_to_make_published_paper_figures_tables/Supplementarytable3_compare_inner_sources.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer3/01_UM_pair_diagnostics.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer3/04_revision_figure_S9.R
#################

##max of the two coverages, capped at 1; pairs below 0.1 are removed from UM (step 2.2)
CUT <- 0.1
FigS1D <- fread(paste0(REV, 'R3Task1_pair_table.tsv'))[, .(TF_cell, comparison, max_coverage_similarity = pmin(max_cov, 1))]
FigS1D[, band := factor(ifelse(max_coverage_similarity < CUT, 'below', 'above'), names(col_band))]
FigS1D[, .N, by = .(comparison, band)]
save_data(FigS1D, 'FigureS1D', 'FigureS1D_max_coverage_similarity.tsv')

count_D <- FigS1D[, .(n = .N), by = .(comparison, band)][, pct := 100 * n / sum(n), by = comparison]
count_D[, label := sprintf('%s 0.1: %s (%.1f%%)', ifelse(band == 'below', '<', '≥'), formatC(n, big.mark = ',', format = 'd'), pct)]
count_D[, vjust := ifelse(band == 'below', 1.5, 3)]
pS1D <- ggplot(FigS1D, aes(max_coverage_similarity, fill = band)) +
  geom_histogram(binwidth = 0.05, boundary = 0, colour = 'white', linewidth = 0.4) +
  geom_vline(xintercept = CUT, linetype = 'dashed', linewidth = 1.2, colour = '#1a1a1a') +
  geom_text(data = count_D, aes(x = 1, y = Inf, label = label, colour = band, vjust = vjust), hjust = 1, size = TXT * 0.95, fontface = 'bold', inherit.aes = FALSE) +
  facet_wrap(~comparison, ncol = 2, scales = 'free_y') +
  scale_fill_manual(values = col_band, guide = 'none') +
  scale_colour_manual(values = col_band_txt, guide = 'none') +
  scale_x_continuous(breaks = c(0, 0.1, 0.25, 0.5, 0.75, 1), labels = c('0', '0.1', '0.25', '0.5', '0.75', '1')) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = 'Max coverage similarity', y = 'TF–cell\nline pairs') + th +
  theme(strip.background = element_blank(), strip.text = element_text(size = 38, face = 'bold'), panel.spacing = unit(2.5, 'lines'))
save_panel(pS1D, 'FigureS1D_max_coverage_similarity', W['D'], H['D'])


###############
####FigureS1E bp overlap of UM TFBSs and the DHS Index
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/27_UM_DHS_index_bp_overlap.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/28_response_figure3.R
#################

##DHS Index (Meuleman et al. 2020)
FigS1E <- fread(paste0(REV, 'Task4_UM_DHSIndex_venn_bp.tsv'))[, .(genome, UM_bp, DHS_bp, shared_bp, union_bp, UM_only_pct, shared_pct, DHS_only_pct)]
FigS1E
save_data(FigS1E, 'FigureS1E', 'FigureS1E_UM_DHSIndex_venn_bp.tsv')

##area-proportional circles drawn manually
lens_area <- function(r1, r2, dd) {
  if (dd >= r1 + r2) return(0)
  if (dd <= abs(r1 - r2)) return(pi * min(r1, r2)^2)
  r1^2 * acos((dd^2 + r1^2 - r2^2) / (2 * dd * r1)) + r2^2 * acos((dd^2 + r2^2 - r1^2) / (2 * dd * r2)) -
    0.5 * sqrt((-dd + r1 + r2) * (dd + r1 - r2) * (dd - r1 + r2) * (dd + r1 + r2))
}
circle <- function(x0, r, n = 400) { t <- seq(0, 2 * pi, length.out = n); data.table(x = x0 + r * cos(t), y = r * sin(t)) }
CHAR_W <- 0.09
s  <- max(FigS1E$UM_bp, FigS1E$DHS_bp); r1 <- sqrt(FigS1E$UM_bp / s); r2 <- sqrt(FigS1E$DHS_bp / s)
dd <- uniroot(function(z) lens_area(r1, r2, z) - pi * FigS1E$shared_bp / s, c(abs(r1 - r2) + 1e-9, r1 + r2 - 1e-9), tol = 1e-10)$root
x1 <- 0; x2 <- dd; lo <- min(x1 - r1, x2 - r2); hi <- max(x1 + r1, x2 + r2); sh <- -(lo + hi) / 2
x1 <- x1 + sh; x2 <- x2 + sh; lo <- lo + sh; hi <- hi + sh
circ <- rbind(cbind(set = 'UM', circle(x1, r1)), cbind(set = 'DHS', circle(x2, r2)))[, set := factor(set, levels = names(col_venn))]
reg <- data.table(region = c('U', 'both', 'X'), bp = FigS1E[, c(UM_bp - shared_bp, shared_bp, DHS_bp - shared_bp)],
                  from = c(x1 - r1, x2 - r2, x1 + r1), to = c(x2 - r2, x1 + r1, x2 + r2))
reg[, label := sprintf('%s Mb\n%.1f%%', formatC(round(bp / 1e6), format = 'd', big.mark = ','), 100 * bp / FigS1E$union_bp)]
reg[, `:=`(mid = (from + to) / 2, fits = (to - from) >= CHAR_W * nchar(sub('\n.*', '', label)) + 0.15,
           hw = CHAR_W * pmax(nchar(sub('\n.*', '', label)), nchar(sub('.*\n', '', label))) / 2)]
reg[, `:=`(lx = mid, txt_col = ifelse(region == 'U', '#1a1a1a', 'white'))]
reg[region == 'U' & fits == FALSE, lx := lo - 0.2 - hw]
stopifnot(reg[region != 'U', all(fits)], abs(sum(reg$bp) - FigS1E$union_bp) < 1)
segs <- reg[fits == FALSE, .(x = mid, y = 0, xend = lo - 0.08, yend = 0)]
reg

pS1E <- ggplot() +
  geom_polygon(data = circ, aes(x, y, group = set, fill = set), alpha = 0.8, colour = 'white', linewidth = 1.2) +
  geom_segment(data = segs, aes(x, y, xend = xend, yend = yend), linewidth = 0.8, colour = '#1a1a1a') +
  geom_text(data = reg, aes(lx, 0, label = label, colour = txt_col), size = TXT, lineheight = 0.9) +
  scale_colour_identity() +
  scale_fill_manual(values = col_venn, labels = c(UM = 'UM TFBS', DHS = 'DHS Index'), name = NULL) +
  coord_equal(xlim = c(min(lo, reg$lx - reg$hw) - 0.05, hi + 0.05), ylim = c(-1.02, 1.02), expand = FALSE, clip = 'off') +
  guides(fill = guide_legend(ncol = 1, override.aes = list(alpha = 0.8, colour = NA))) +
  theme_void(base_size = 38) +
  theme(legend.position = 'inside', legend.position.inside = c(0, 1), legend.justification = c(0, 1),
        legend.text = element_text(size = 33), legend.key.size = unit(1.5, 'lines'),
        plot.margin = margin(12, 16, 12, 12), plot.tag = element_text(size = 46, face = 'bold'))
save_panel(pS1E, 'FigureS1E_UM_DHSIndex_venn', W['E'], H['E'])


###############
####FigureS1F UM sites inside the DHS Index, pioneer vs other TFs
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/25_DHS_index_uncovered_analysis.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/28_response_figure3.R
#################

##TFs with >= 1,000 UM sites; two-sided Wilcoxon rank-sum test
FigS1F <- fread(paste0(REV, 'Task4_UM_outside_DHSIndex_by_TF.tsv'))[n_sites >= 1000,
  .(TF, n_sites, frac_in_DHS, group = factor(ifelse(pioneer, 'Pioneer', 'Other'), levels = c('Other', 'Pioneer')))]
wt <- wilcox.test(FigS1F[group == 'Pioneer', frac_in_DHS], FigS1F[group == 'Other', frac_in_DHS])
test_F <- FigS1F[, .(n = .N, median = median(frac_in_DHS), q1 = quantile(frac_in_DHS, 0.25), q3 = quantile(frac_in_DHS, 0.75)), keyby = group]
test_F[, `:=`(wilcox_W = unname(wt$statistic), wilcox_p = wt$p.value)]
test_F
save_data(FigS1F, 'FigureS1F', 'FigureS1F_TF_sites_inside_DHSIndex.tsv')
save_data(test_F, 'FigureS1F', 'FigureS1F_wilcoxon.tsv')

ybr <- max(FigS1F$frac_in_DHS) + 0.06
pS1F <- ggplot(FigS1F, aes(group, frac_in_DHS, fill = group)) +
  geom_boxplot(width = 0.6, colour = '#3d3d3a', linewidth = 0.9, outlier.size = 1.4) +
  annotate('segment', x = 1, xend = 2, y = ybr, yend = ybr, linewidth = 1) +
  annotate('segment', x = c(1, 2), xend = c(1, 2), y = ybr, yend = ybr - 0.03, linewidth = 1) +
  annotate('text', x = 1.5, y = ybr + 0.02, label = sprintf('p = %.1e', wt$p.value), size = TXT, vjust = 0) +
  scale_fill_manual(values = col_pioneer, guide = 'none') +
  scale_x_discrete(labels = setNames(paste0(test_F$group, ' TFs\n(n = ', formatC(test_F$n, format = 'd', big.mark = ','), ')'), test_F$group)) +
  scale_y_continuous(labels = pct, limits = c(0, ybr + 0.13), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(x = NULL, y = 'Sites inside\nDHS Index') + th
save_panel(pS1F, 'FigureS1F_pioneer_vs_other_TFs', W['F'], H['F'])


###############
####FigureS1G TFs with < 25% of UM sites inside the DHS Index
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/26_low_DHS_index_TFs.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/28_response_figure3.R
#################

group_of <- c('C2H2 zinc-finger (HEK293 / 293T ChIP)' = 'C2H2 zinc finger', 'Lineage TF' = 'Lineage TF',
              'Nuclear lamina' = 'Unknown', 'Chromatin regulator, not sequence-specific' = 'Unknown')
FigS1G <- fread(paste0(REV, 'Task4_TFs_below25pct_DHSIndex_summary.tsv'))[, .(TF, category, group = group_of[category], n_sites, frac_in_DHS, frac_in_repeat)]
stopifnot(nrow(FigS1G) == 17, all(FigS1G$frac_in_DHS < 0.25), !anyNA(FigS1G$group))
##red dashed lines: all UM sites inside the DHS Index under random placement (left), all UM sites in RepeatMasker repeats (right)
ref_G <- data.table(side = c('Inside DHS Index', 'In repeats'), label = c('Random', 'All UM sites'),
                    value = c(fread(paste0(REV, 'Task4_UM_outside_DHSIndex_overall.tsv'))$frac_in_DHS_chance,
                              fread(paste0(REV, 'Task4_TFs_below25pct_DHSIndex_baseline.tsv'))$frac_in_repeat))
FigS1G
ref_G
save_data(FigS1G, 'FigureS1G', 'FigureS1G_low_DHSIndex_TFs.tsv')
save_data(ref_G, 'FigureS1G', 'FigureS1G_reference_lines.tsv')

##0% in the middle: left half 0-30% inside the DHS Index (white stripes), right half 0-100% in repeats
LMAX <- 0.3
FigS1G[, group := factor(group, levels = names(col_cat))]
FigS1G[, TF_f := factor(TF, levels = FigS1G[order(group, -frac_in_DHS), TF])]
bars_G <- rbind(FigS1G[, .(TF_f, group, x = -frac_in_DHS / LMAX)], FigS1G[, .(TF_f, group, x = frac_in_repeat)])
ref_G[, x := ifelse(side == 'Inside DHS Index', -value / LMAX, value)]
nT <- nrow(FigS1G)
DX <- 0.07; STEP <- 0.035; HW <- 0.35
hatch <- rbindlist(lapply(seq_len(nT), function(k) {
  i <- as.integer(FigS1G$TF_f[k]); xmin <- -FigS1G$frac_in_DHS[k] / LMAX; xmax <- 0
  x0 <- seq(xmin - DX, xmax, by = STEP)
  t0 <- pmax(0, (xmin - x0) / DX); t1 <- pmin(1, (xmax - x0) / DX); ok <- t1 > t0
  data.table(x = x0[ok] + DX * t0[ok], y = i - HW + 2 * HW * t0[ok], xend = x0[ok] + DX * t1[ok], yend = i - HW + 2 * HW * t1[ok])
}))

pS1G <- ggplot(bars_G, aes(x, TF_f, fill = group)) +
  geom_col(width = 2 * HW) +
  geom_segment(data = hatch, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, colour = 'white', linewidth = 0.7) +
  annotate('segment', x = 0, xend = 0, y = 0.4, yend = nT + 0.6, linewidth = 1) +
  geom_segment(data = ref_G, aes(x = x, xend = x, y = 0.4, yend = nT + 0.6), inherit.aes = FALSE, linetype = 'dashed', colour = 'red', linewidth = 1.1) +
  geom_text(data = ref_G, aes(x = x, y = nT + 0.85, label = label), inherit.aes = FALSE, colour = 'red', size = TXT * 0.9, hjust = -0.06) +
  annotate('text', x = c(-0.5, 0.5), y = nT + 2.05, label = c('Inside DHS Index', 'In repeats'), size = TXT, vjust = 0.5) +
  scale_fill_manual(values = col_cat) +
  scale_x_continuous(breaks = c(-c(0.3, 0.2, 0.1) / LMAX, 0, 0.25, 0.5, 0.75, 1), labels = c(30, 20, 10, 0, 25, 50, 75, 100),
                     limits = c(-1.03, 1.03), expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 2.65))) +
  labs(x = 'TF sites (%)', y = NULL) + th +
  theme(legend.position = 'bottom') +
  guides(fill = guide_legend(nrow = 1))
save_panel(pS1G, 'FigureS1G_low_DHSIndex_TFs', W['G'], H['G'])


###############
####FigureS1 combined: UM filtering [A | B C / D], DHS Index [E / F | G]
###############

row_of <- function(p, k) wrap_plots(lapply(p, free), widths = W[k])
right <- wrap_plots(row_of(list(pS1B, pS1C), c('B', 'C')), free(pS1D), ncol = 1, heights = H[c('B', 'D')])
top <- wrap_plots(free(pS1A), right, widths = c(W['A'], W['D']))
left <- wrap_plots(free(pS1E), free(pS1F), ncol = 1, heights = H[c('E', 'F')])
bottom <- wrap_plots(left, free(pS1G), widths = W[c('E', 'G')])
FigS1 <- wrap_plots(top, bottom, ncol = 1, heights = H[c('A', 'G')]) +
  plot_annotation(tag_levels = 'A')
save_panel(FigS1, 'FigureS1', 28, 24)
