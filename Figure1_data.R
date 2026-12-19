######
######package load
######
library(data.table)
library(GenomicRanges)

DATA <- '/home/shitingl/code_part/Rscript_all/methyenrich_TFBSdatabase/TFBS_database_create_validation/paper_final_code/all_data_for_figures/'
MID  <- '/nfs/value/data1/shiting/methy_enrich_chip_WGBS_preprocessing/regional_analysis_results/middle_reference_files/'

TILE <- 100
assay <- c(UniBind = 'ChIP', UM = 'ChIP+ATAC', Factorbook = 'ChIP+DNase', ENCODE_footprint = 'DNase', RegulomeDB = 'DNase+ATAC')

##all TFBS regions of each database
database_files <- list(
  hg38 = list(Factorbook = c('factorbook_chipseq_hg38_all_TFBS_sorted.rds', 'factorbook_rDHS_hg38_all_TFBS_sorted.rds'),
              UniBind = 'unibind_hg38_all_TFBS_gr.rds',
              UM = 'UM_hg38_TFBS.rds',
              ENCODE_footprint = 'final_encode_footprint_hg38_all_TFBS_gr.rds',
              RegulomeDB = c('Regulome_DB_DNase_seq_GR_list.rds', 'Regulome_DB_ATAC_seq_GR_list.rds')),
  mm10 = list(UniBind = 'unibind_mm10_all_TFBS_gr.rds',
              UM = 'UM_mm10_TFBS.rds'))

save_data <- function(d, panel, name) {
  dir.create(paste0(DATA, panel), showWarnings = FALSE)
  fwrite(d, paste0(DATA, panel, '/', name), sep = '\t')
}

##merge all TFBSs of one database into non-overlapping regions
read_regions <- function(files) {
  gr <- lapply(files, function(f) {
    x <- readRDS(paste0(MID, f))
    if (!is(x, 'GRanges')) x <- unlist(GRangesList(do.call(c, x)), use.names = FALSE)
    granges(x)
  })
  reduce(do.call(c, gr), ignore.strand = TRUE)
}

##cut the merged regions into tiles of at most TILE bp
tile_regions <- function(gr) unlist(tile(reduce(gr), width = TILE))

##tile the union of all databases, a tile belongs to a database when it contains the midpoint of one of the database's own tiles
upset_counts <- function(genome) {
  db <- lapply(database_files[[genome]], read_regions)
  chr <- Reduce(intersect, lapply(db, function(x) as.character(unique(seqnames(x)))))
  db <- lapply(db, function(x) x[seqnames(x) %in% chr])
  union_tiles <- tile_regions(unlist(GRangesList(db), use.names = FALSE))
  member <- as.data.table(lapply(db, function(x) {
    own <- tile_regions(x)
    as.integer(overlapsAny(union_tiles, GRanges(seqnames(own), IRanges(mid(ranges(own)), width = 1))))
  }))
  member <- member[rowSums(member) > 0]
  inter <- member[, .(intersection_size = .N), by = names(member)][order(-intersection_size)]
  sets <- data.table(set = names(member), set_size = colSums(member))[order(-set_size)]
  sets[, assay := assay[set]]
  list(inter = inter, sets = sets)
}


###############
####Figure1B hg38 region overlap between databases
###############

Fig1B <- upset_counts('hg38')
save_data(Fig1B$inter, 'Figure1B', 'Figure1B_hg38_intersection_size.tsv')
save_data(Fig1B$sets, 'Figure1B', 'Figure1B_hg38_set_size.tsv')


###############
####Figure1C mm10 region overlap between databases
###############

Fig1C <- upset_counts('mm10')
save_data(Fig1C$inter, 'Figure1C', 'Figure1C_mm10_intersection_size.tsv')
save_data(Fig1C$sets, 'Figure1C', 'Figure1C_mm10_set_size.tsv')
