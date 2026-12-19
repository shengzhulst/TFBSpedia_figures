options(bitmapType = "cairo")
######
######package load
######
library(data.table)
library(GenomicRanges)
library(chipenrich.data)
library(ggplot2)
library(patchwork)

DATA <- '/home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/paper_final_code/all_data_for_figures/'
FIG  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/figures/'
SRC  <- '/nfs/value/doubleshot/shiting/'
CMP  <- '/nfs/value/data1/shiting/methy_enrich_chip_WGBS_preprocessing/regional_analysis_results/middle_reference_files/final_database_gr_comparisons/'
REV  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/revision/revision_figures/'
VIS  <- '/data/shiting/paper_stuff/TFBS_database_tables_figures/file_for_vis/'

genome_length <- c(hg38 = 3088286401, mm10 = 2652783500)
main_chr <- list(hg38 = paste0('chr', c(1:22, 'X', 'Y')), mm10 = paste0('chr', c(1:19, 'X', 'Y')))

col_TFBS <- c('UniBind' = '#FFC96F', 'UM' = '#FF7D29', 'Factorbook' = '#FEFFD2', 'ENCODE_footprint' = '#ACD793',
              'RegulomeDB' = '#5E9F5F', 'Intersection' = '#0D92F4', 'Union' = '#8B5DFF')
col_eval <- readRDS(paste0(VIS, 'color_temp_eval.rds'))
eval_label <- c(All_evaluation_regions = 'All evaluation regions', TE = 'TE', rE2G.enhancer = 'rE2G enhancer',
                H3K4me1 = 'H3K4me1', cCREs = 'cCREs', Enhancer = 'Enhancer', H3K27ac = 'H3K27ac', Promoters = 'Promoters',
                Cookbook_chip.seq = 'Codebook ChIP-seq', H3K4me3 = 'H3K4me3', Blacklist = 'Blacklist',
                Cookbook_GHT.SELEX = 'Codebook GHT-SELEX', GTEx_eQTL = 'GTEx eQTL', varied_CpGs = 'Variable CpGs',
                GWAS_catelog = 'GWAS catalog')
col_length <- c(Longest25 = '#00968f', Shortest75 = '#e34948', All = '#8B5DFF')
length_label <- c(All = 'All', Longest25 = 'Longest 25%', Shortest75 = 'Shortest 75%')

PANEL <- 8
TXT <- 8
th <- theme_classic(base_size = 26) +
  theme(strip.background = element_blank(), strip.text = element_text(face = 'bold', size = 26),
        axis.text = element_text(colour = '#1a1a1a', size = 22), axis.title = element_text(size = 26),
        axis.line = element_line(linewidth = 0.9), axis.ticks = element_line(linewidth = 0.9),
        plot.title = element_text(face = 'bold', size = 26, hjust = 0.5),
        panel.spacing = unit(1.2, 'lines'), plot.margin = margin(12, 16, 12, 12),
        plot.tag = element_text(size = 34, face = 'bold'))

save_panel <- function(p, name, w = PANEL, h = PANEL) {
  ggsave(paste0(FIG, name, '.pdf'), p, width = w, height = h, device = cairo_pdf)
  ggsave(paste0(FIG, name, '.png'), p, width = w, height = h, dpi = 300)
}
save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}
to_dt <- function(l) rbindlist(lapply(l, function(x) data.table(chr = as.character(seqnames(x)), start = start(x), end = end(x))), idcol = 'set')
bp_covered <- function(d) sum(as.numeric(width(reduce(GRanges(d$chr, IRanges(d$start, d$end))))))
fmt_pct <- function(v) ifelse(v < 0.01, '<0.01%', sprintf('%.2f%%', v))
fmt_p <- function(p) ifelse(p < 2.2e-16, 'p<2.2e-16', ifelse(p < 0.001, sprintf('p=%.1e', p), sprintf('p=%.3g', p)))
wp <- function(a, b) wilcox.test(a, b, paired = TRUE)$p.value

coverage_bar <- function(d, cols, title) {
  ggplot(d, aes(percent, factor(label, levels = rev(label)), fill = set)) +
    geom_col(width = 0.75, colour = '#1a1a1a', linewidth = 0.3) +
    geom_text(aes(label = fmt_pct(percent)), hjust = -0.12, size = TXT * 0.85) +
    scale_fill_manual(values = cols, guide = 'none') +
    scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
    labs(x = 'Genome covered (%)', y = NULL, title = title) + th
}
##log10(length) bins of 0.1
length_bins <- function(tfbs, g, db_order) {
  u <- unique(tfbs[chr %in% main_chr[[g]]], by = c('set', 'chr', 'start', 'end'))
  h <- u[, .(count = .N), by = .(database = set, bin = floor(log10(end - start + 1) * 10 + 1e-9))]
  h[, `:=`(genome = g, log10_length_start = bin / 10, log10_length_end = (bin + 1) / 10, n_regions = sum(count)), by = database]
  h[, database := factor(database, levels = db_order)]
  h[order(database, bin), .(genome, database, n_regions, log10_length_start, log10_length_end, count)]
}
length_hist <- function(h, title) {
  lab <- unique(h[, .(database, lab = sprintf("bold('%s')~~'n = %s'", database, formatC(n_regions, format = 'd', big.mark = ',')))])
  ggplot(h, aes(xmin = log10_length_start, xmax = log10_length_end, ymin = 0, ymax = count / 1e6, fill = database)) +
    geom_rect(colour = '#1a1a1a', linewidth = 0.3) +
    geom_text(data = lab, aes(x = 3, y = Inf, label = lab), parse = TRUE, inherit.aes = FALSE, hjust = 1, vjust = 1.2, size = TXT * 0.95) +
    facet_grid(database ~ ., scales = 'free_y') +
    scale_x_continuous(breaks = seq(1, 3, 0.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = function(l) { b <- pretty(c(0, l[2]), n = 2); c(0, max(b[b <= l[2]])) }, expand = expansion(mult = c(0, 0.08))) +
    coord_cartesian(xlim = c(0.75, 3)) +
    scale_fill_manual(values = col_TFBS, guide = 'none') +
    labs(x = 'log10 region length (bp)', y = 'TFBS regions (millions)', title = title) + th +
    theme(strip.text = element_blank(), panel.spacing.y = unit(0.8, 'lines'), plot.margin = margin(12, 40, 12, 12))
}


###############
####FigureS2A hg38 evaluation region coverage of the genome
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/final_genome_level_evaluation/summarize_evaluation_matrices.R
#################

histone_hg38 <- readRDS(paste0(SRC, 'cistrome_data/human_histone/TF_histone_modification_gr_list.rds'))
eval_hg38 <- to_dt(list(
  GWAS_catelog       = readRDS(paste0(SRC, 'GWAS_catelog/GWAS_all_sig_gr_reduced.rds')),
  Enhancer           = enhancer.hg38,
  Promoters          = promoters(tss.hg38),
  rE2G.enhancer      = readRDS(paste0(SRC, 'rE2G/final_r2g_gr_merged.rds')),
  varied_CpGs        = readRDS(paste0(SRC, 'GSE186458_DNA_methylation_atlas/processed_result/81_tissue_cell_type_most_variable_CpGs.rds')),
  H3K27ac            = histone_hg38$H3K27ac,
  H3K4me1            = histone_hg38$H3K4me1,
  H3K4me3            = histone_hg38$H3K4me3,
  Blacklist          = readRDS(paste0(SRC, 'ENCODE_data/ENCODE_blacklist/blacklist_hg38_gr.rds')),
  GTEx_eQTL          = readRDS(paste0(SRC, 'Gtex_eQTL/eQTL_location_information_gr_final.rds')),
  Cookbook_chip.seq  = readRDS(paste0(SRC, 'external_TFBS_database/CookBook/Chip_seq/Cookbook_chip_seq_reduce_saved.rds')),
  Cookbook_GHT.SELEX = readRDS(paste0(SRC, 'external_TFBS_database/CookBook/GHT-SELEX/GHT_SELEX_reduce_saved.rds')),
  cCREs              = readRDS(paste0(SRC, 'ENCODE_data/ENCODE_cCREs/cCREs_hg38_gr.rds')),
  TE                 = readRDS(paste0(SRC, 'UCSC_table_browser/TE/dfam_TE/TE_hg38_gr.rds'))))

FigS2A <- rbind(data.table(set = 'All_evaluation_regions', bp = bp_covered(eval_hg38)), eval_hg38[, .(bp = bp_covered(.SD)), by = set])
FigS2A[, `:=`(genome = 'hg38', label = unname(eval_label[set]), percent = 100 * bp / genome_length['hg38'])]
FigS2A <- FigS2A[order(-percent), .(genome, set, label, bp, percent)]
FigS2A
save_data(FigS2A, 'FigureS2A', 'FigureS2A_hg38_evaluation_region_coverage.tsv')

pS2A <- coverage_bar(FigS2A, col_eval, 'hg38')
save_panel(pS2A, 'FigureS2A_hg38_evaluation_region_coverage')


###############
####FigureS2B hg38 TFBS database coverage of the genome
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/final_genome_level_evaluation/summarize_TFBS_databases.R
#################

list_of_hg38 <- readRDS(paste0(CMP, 'list_of_hg38.rds'))
names(list_of_hg38) <- c('Intersection', 'ENCODE_footprint', 'Factorbook', 'RegulomeDB', 'UM', 'UniBind', 'Union_long', 'Union')
tfbs_hg38 <- to_dt(list_of_hg38[names(list_of_hg38) != 'Union_long'])
rm(list_of_hg38)

FigS2B <- tfbs_hg38[, .(bp = bp_covered(.SD)), by = set]
FigS2B[, `:=`(genome = 'hg38', label = set, percent = 100 * bp / genome_length['hg38'])]
FigS2B <- FigS2B[order(-percent), .(genome, set, label, bp, percent)]
FigS2B
save_data(FigS2B, 'FigureS2B', 'FigureS2B_hg38_TFBS_database_coverage.tsv')

pS2B <- coverage_bar(FigS2B, col_TFBS, 'hg38')
save_panel(pS2B, 'FigureS2B_hg38_TFBS_database_coverage')


###############
####FigureS2C hg38 TFBS region length distribution
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/final_genome_level_evaluation/summarize_TFBS_databases.R
#################

##unique regions on chr1-22, X, Y (the Union definition of FigureS2G)
FigS2C <- length_bins(tfbs_hg38, 'hg38', c('Union', 'Intersection', 'UM', 'ENCODE_footprint', 'Factorbook', 'UniBind', 'RegulomeDB'))
unique(FigS2C[, .(database, n_regions)])
save_data(FigS2C, 'FigureS2C', 'FigureS2C_hg38_TFBS_region_length_bins.tsv')

pS2C <- length_hist(FigS2C, 'hg38')
save_panel(pS2C, 'FigureS2C_hg38_TFBS_region_length', 1.5 * PANEL, PANEL)
rm(tfbs_hg38)


###############
####FigureS2D mm10 evaluation region coverage of the genome
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/final_genome_level_evaluation/summarize_evaluation_matrices.R
#################

histone_mm10 <- readRDS(paste0(SRC, 'cistrome_data/mouse_histone/TF_histone_modification_gr_list_mm10.rds'))
eval_mm10 <- to_dt(list(
  Enhancer  = get(load(paste0(SRC, 'chipenrichdata/enhancer.mm10.RData'))),
  Promoters = promoters(tss.mm10),
  H3K27ac   = histone_mm10$H3K27ac,
  H3K4me1   = histone_mm10$H3K4me1,
  H3K4me3   = histone_mm10$H3K4me3,
  Blacklist = readRDS(paste0(SRC, 'ENCODE_data/ENCODE_blacklist/blacklist_mm10_gr.rds')),
  cCREs     = readRDS(paste0(SRC, 'ENCODE_data/ENCODE_cCREs/cCREs_mm10_gr.rds')),
  TE        = readRDS(paste0(SRC, 'UCSC_table_browser/TE/dfam_TE/TE_mm10_gr.rds'))))

FigS2D <- rbind(data.table(set = 'All_evaluation_regions', bp = bp_covered(eval_mm10)), eval_mm10[, .(bp = bp_covered(.SD)), by = set])
FigS2D[, `:=`(genome = 'mm10', label = unname(eval_label[set]), percent = 100 * bp / genome_length['mm10'])]
FigS2D <- FigS2D[order(-percent), .(genome, set, label, bp, percent)]
FigS2D
save_data(FigS2D, 'FigureS2D', 'FigureS2D_mm10_evaluation_region_coverage.tsv')

pS2D <- coverage_bar(FigS2D, col_eval, 'mm10')
save_panel(pS2D, 'FigureS2D_mm10_evaluation_region_coverage')


###############
####FigureS2E mm10 TFBS database coverage of the genome
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/final_genome_level_evaluation/summarize_TFBS_databases.R
#################

list_of_mm10 <- readRDS(paste0(CMP, 'list_of_mm10.rds'))
names(list_of_mm10) <- c('UM', 'UniBind', 'Union')
##the stored mm10 Union was reduced per strand; merge it ignoring strand, as the hg38 Union
list_of_mm10$Union <- reduce(list_of_mm10$Union, ignore.strand = TRUE)
tfbs_mm10 <- to_dt(list_of_mm10)
rm(list_of_mm10)

FigS2E <- tfbs_mm10[, .(bp = bp_covered(.SD)), by = set]
FigS2E[, `:=`(genome = 'mm10', label = set, percent = 100 * bp / genome_length['mm10'])]
FigS2E <- FigS2E[order(-percent), .(genome, set, label, bp, percent)]
FigS2E
save_data(FigS2E, 'FigureS2E', 'FigureS2E_mm10_TFBS_database_coverage.tsv')

pS2E <- coverage_bar(FigS2E, col_TFBS, 'mm10')
save_panel(pS2E, 'FigureS2E_mm10_TFBS_database_coverage')


###############
####FigureS2F mm10 TFBS region length distribution
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/final_genome_level_evaluation/summarize_TFBS_databases.R
#################

##unique regions on chr1-19, X, Y (the Union definition of FigureS2G)
FigS2F <-length_bins(tfbs_mm10, 'mm10', c('Union', 'UM', 'UniBind'))
unique(FigS2F[, .(database, n_regions)])
save_data(FigS2F, 'FigureS2F', 'FigureS2F_mm10_TFBS_region_length_bins.tsv')

pS2F <- length_hist(FigS2F, 'mm10')
save_panel(pS2F, 'FigureS2F_mm10_TFBS_region_length', 1.5 * PANEL, PANEL)
rm(tfbs_mm10)


###############
####FigureS2G Union TFBSpedia length distribution, longest 25% vs shortest 75%
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/17_union_length_SEdb.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/29_SEdb_length_split_25_50.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/21_response_figure2.R
#################

##cutoff = whole-bp length whose share of regions at or above it is closest to 25%
length_cut <- fread(paste0(REV, 'Task7_Union_length_split_cutoffs.tsv'))[target_pct == 25]
stopifnot(all(length_cut$total_regions == c(FigS2C[database == 'Union', n_regions[1]], FigS2F[database == 'Union', n_regions[1]])))
length_cut
FigS2G <- fread(paste0(REV, 'Task7_Union_width_counts.tsv'))
FigS2G[, frac := N / sum(N), by = genome]
FigS2G <- merge(FigS2G, length_cut[, .(genome, cutoff_bp)], by = 'genome')
FigS2G[, group := ifelse(width >= cutoff_bp, 'Longest25', 'Shortest75')]
save_data(FigS2G, 'FigureS2G', 'FigureS2G_Union_width_counts.tsv')
save_data(length_cut, 'FigureS2G', 'FigureS2G_Union_length_cutoffs.tsv')

XMAX <- 100
cut_lab <- length_cut[, .(genome, cutoff_bp, y = FigS2G[, max(frac)] * 1.02, lab = sprintf('≥ %d bp', cutoff_bp))]
pS2G <- ggplot(FigS2G[width <= XMAX], aes(width, frac, fill = factor(group, levels = c('Shortest75', 'Longest25')))) +
  geom_col(width = 0.85) +
  geom_vline(data = cut_lab, aes(xintercept = cutoff_bp - 0.5), linetype = 'dashed', linewidth = 1) +
  geom_text(data = cut_lab, aes(cutoff_bp + 1.5, y, label = lab), inherit.aes = FALSE, hjust = 0, vjust = 1, size = TXT) +
  facet_wrap(~ genome, ncol = 1) +
  scale_fill_manual(values = col_length[c('Shortest75', 'Longest25')], labels = length_label[c('Shortest75', 'Longest25')], name = NULL) +
  scale_x_continuous(limits = c(0, XMAX + 1), breaks = seq(0, XMAX, 25), expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) paste0(100 * x, '%'), expand = expansion(mult = c(0, 0.05))) +
  labs(x = 'Region length (bp)', y = 'TFBS regions') + th +
  theme(legend.position = c(0.72, 0.2), legend.text = element_text(size = 22), legend.key.size = unit(1.4, 'lines'),
        plot.margin = margin(12, 34, 12, 12))
save_panel(pS2G, 'FigureS2G_Union_length_distribution')


###############
####FigureS2H Union TFBSpedia enrichment in the SEs of each human SEdb sample
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/29_SEdb_length_split_25_50.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/21_response_figure2.R
#################

##enrichment = (Union bp in the sample's SEs / the sample's SE bp) / (Union bp / non-gap genome bp)
enr_split <- fread(paste0(REV, 'Task7_SEdb_per_sample_enrichment_splits.tsv'))
FigS2H <- enr_split[genome == 'hg38', .(sample, SE_bp, All_enrichment, Longest25_enrichment, Shortest75_enrichment)]
stopifnot(nrow(FigS2H) == 3390)
save_data(FigS2H, 'FigureS2H', 'FigureS2H_SEdb_per_sample_enrichment.tsv')

enr_H <- melt(FigS2H, id.vars = 'sample', measure.vars = paste0(names(length_label), '_enrichment'), variable.name = 'set', value.name = 'enr')
enr_H[, set := factor(length_label[sub('_enrichment', '', set)], levels = length_label)]
##paired tests: longest 25% vs shortest 75%, longest 25% vs all
test_H <- rbindlist(lapply(c('Shortest75', 'All'), function(b) FigS2H[, .(panel = 'H', genome = 'hg38', group = 'All 3,390 human samples',
  comparison = paste('Longest25 vs', b), n = .N, median_longest25 = median(Longest25_enrichment), median_other = median(get(paste0(b, '_enrichment'))),
  samples_longest_gt_other = sum(Longest25_enrichment > get(paste0(b, '_enrichment'))),
  p = wp(Longest25_enrichment, get(paste0(b, '_enrichment'))))]))
test_H[, p_label := fmt_p(p)]
test_H
save_data(test_H, 'FigureS2H', 'FigureS2H_wilcoxon.tsv')

ytop <- max(enr_H$enr)
br <- data.table(x = c(2, 1), xend = c(3, 2), y = ytop + c(0.3, 1.05), lab = test_H$p_label)
pS2H <- ggplot(enr_H, aes(set, enr, fill = set)) +
  geom_hline(yintercept = 1, linetype = 'dashed', linewidth = 1) +
  geom_violin(width = 0.85, colour = NA, scale = 'width') +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = 'white', linewidth = 0.9) +
  geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = br, aes(x = x, xend = x, y = y, yend = y - 0.12), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = br, aes(x = xend, xend = xend, y = y, yend = y - 0.12), inherit.aes = FALSE, linewidth = 1) +
  geom_text(data = br, aes(x = (x + xend) / 2, y = y + 0.08, label = lab), inherit.aes = FALSE, size = TXT, vjust = 0) +
  scale_fill_manual(values = setNames(col_length[names(length_label)], length_label), guide = 'none') +
  scale_x_discrete(labels = function(x) sub(' ', '\n', x)) +
  scale_y_continuous(breaks = 0:5) +
  coord_cartesian(ylim = c(0, ytop + 1.65)) +
  labs(x = NULL, y = 'Enrichment in sample SEs\n(observed / expected bp)') + th
save_panel(pS2H, 'FigureS2H_SEdb_per_sample_enrichment')


###############
####FigureS2I Union TFBSpedia enrichment in the SEs of example cell types
###############
#################
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/18c_select_SEdb_samples.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/29_SEdb_length_split_25_50.R
#### /home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/All_revision_part/reviewer1/21_response_figure2.R
#################

##SEdb samples of example cell types among the best-studied TFBSpedia cell types
EXAMPLES <- c('K562', 'HepG2', 'HEK293', 'ES cells', 'BMDM', 'Liver')
FigS2I <- merge(fread(paste0(REV, 'Task7_SEdb_top_cell_samples.tsv'))[cell_type %in% EXAMPLES, .(genome, cell_type, sample)],
                enr_split[, .(genome, sample, SE_bp, All_enrichment, Longest25_enrichment, Shortest75_enrichment)], by = c('genome', 'sample'))
stopifnot(setequal(unique(FigS2I$cell_type), EXAMPLES), !anyNA(FigS2I$Longest25_enrichment))
save_data(FigS2I, 'FigureS2I', 'FigureS2I_SEdb_cell_type_per_sample_enrichment.tsv')

enr_I <- melt(FigS2I, id.vars = c('genome', 'cell_type', 'sample'), measure.vars = c('Longest25_enrichment', 'Shortest75_enrichment'),
              variable.name = 'set', value.name = 'enr')
enr_I[, `:=`(set = factor(sub('_enrichment', '', set), levels = c('Longest25', 'Shortest75')), cell_type = factor(cell_type, levels = EXAMPLES))]
test_I <- FigS2I[, .(panel = 'I', genome = genome[1], n = .N, median_longest25 = median(Longest25_enrichment),
                     median_shortest75 = median(Shortest75_enrichment),
                     samples_longest_gt_shortest = sum(Longest25_enrichment > Shortest75_enrichment),
                     p = wp(Longest25_enrichment, Shortest75_enrichment)), by = .(group = cell_type)]
test_I[, p_label := fmt_p(p)]
test_I
save_data(test_I, 'FigureS2I', 'FigureS2I_wilcoxon.tsv')

##violin outline from samples <= YMAX (samples above are still in the boxes and tests)
YMAX <- 8
enr_I[enr > YMAX, .N, by = .(cell_type, set)]
DX <- 0.2
YB <- YMAX + 0.5
pos <- function(ct, g) match(as.character(ct), EXAMPLES[EXAMPLES %in% unique(FigS2I[genome == g, cell_type])])
p_lab <- test_I[, .(genome, cell_type = group, lab = p_label)]
p_lab[, x := pos(cell_type, genome[1]), by = genome]
pS2I <- ggplot(enr_I, aes(cell_type, enr, fill = set)) +
  geom_hline(yintercept = 1, linetype = 'dashed', linewidth = 1) +
  geom_violin(data = enr_I[enr <= YMAX], position = position_dodge(0.8), width = 0.75, colour = NA, scale = 'width') +
  geom_boxplot(aes(group = interaction(cell_type, set)), position = position_dodge(0.8), width = 0.12,
               outlier.shape = NA, fill = 'white', linewidth = 0.7) +
  geom_segment(data = p_lab, aes(x = x - DX, xend = x + DX, y = YB, yend = YB), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = p_lab, aes(x = x - DX, xend = x - DX, y = YB, yend = YB - 0.27), inherit.aes = FALSE, linewidth = 1) +
  geom_segment(data = p_lab, aes(x = x + DX, xend = x + DX, y = YB, yend = YB - 0.27), inherit.aes = FALSE, linewidth = 1) +
  geom_text(data = p_lab, aes(x, YB + 0.2, label = lab), inherit.aes = FALSE, size = TXT * 0.75, vjust = 0) +
  facet_grid(. ~ genome, scales = 'free_x', space = 'free_x') +
  scale_y_continuous(breaks = seq(0, YMAX, 2)) +
  coord_cartesian(ylim = c(0, YB + 1.3)) +
  scale_fill_manual(values = col_length[c('Longest25', 'Shortest75')], labels = length_label[c('Longest25', 'Shortest75')], name = NULL) +
  labs(x = NULL, y = 'Enrichment in sample SEs\n(observed / expected bp)') + th +
  theme(legend.position = 'bottom', legend.text = element_text(size = 22), legend.key.size = unit(1.4, 'lines'),
        legend.margin = margin(0, 0, 0, 0), axis.text.x = element_text(size = 24, angle = 30, hjust = 1))
save_panel(pS2I, 'FigureS2I_SEdb_cell_type_examples', 1.5 * PANEL, PANEL)


###############
####FigureS2 combined: hg38 [A B C], mm10 [D E F], super-enhancers [G H I]
###############

FigS2 <- wrap_plots(lapply(list(A = pS2A, B = pS2B, C = pS2C, D = pS2D, E = pS2E, F = pS2F, G = pS2G, H = pS2H, I = pS2I), free),
                    design = 'ABC\nDEF\nGHI', widths = c(1, 1, 1.5)) + plot_annotation(tag_levels = 'A')
save_panel(FigS2, 'FigureS2', 3.5 * PANEL, 3 * PANEL)
