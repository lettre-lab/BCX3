#!/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/conda_envs/sc_env/bin/R

library(Seurat)
library(Signac)
library(preprocessCore)
library(ggplot2)


dir.create('plots')
dir.create('data')


integ_obj <- readRDS('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcf/data/singlecell/integ_bm/2_integ_css/seurat_objects/merged_integ.anno.clean.rds')
print(table(integ_obj$celltype))

##=====================
## theme

my_theme <- theme(
        axis.line=element_blank(),
        axis.text.x=element_blank(),
        axis.text.y=element_blank(),
        axis.ticks=element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_blank(),
        legend.position="none",
        panel.background=element_blank(),
        panel.border=element_blank(),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        plot.background=element_blank()
)

##
nclusters <- 120
mincells <- 50
integ_obj$kmeans_cluster <- kmeans(integ_obj@reductions$css_umap@cell.embeddings, centers=nclusters)$cluster

print(sum(table(integ_obj$kmeans_cluster)))
print(table(integ_obj$kmeans_cluster))
print(mean(table(integ_obj$kmeans_cluster)))
print(sd(table(integ_obj$kmeans_cluster)))

#
print(table(integ_obj$kmeans_cluster)[table(integ_obj$kmeans_cluster) > mincells])
print(length(table(integ_obj$kmeans_cluster)[table(integ_obj$kmeans_cluster) > mincells]))
print(sum(table(integ_obj$kmeans_cluster)[table(integ_obj$kmeans_cluster) > mincells]))

valid_clusters <- names(table(integ_obj$kmeans_cluster)[table(integ_obj$kmeans_cluster) > mincells])
integ_obj <- subset(integ_obj, subset=kmeans_cluster %in% valid_clusters)
integ_obj$kmeans_cluster <- factor(integ_obj$kmeans_cluster, levels=valid_clusters)

##
png('plots/integ.kmc.css_umap.png', width=6, height=6, res=1000, units='in')
DimPlot(integ_obj, reduction='css_umap', group.by='kmeans_cluster', label=F, raster=F) + my_theme + ggtitle('')
dev.off()

pdf('plots/integ.kmc.css_umap.pdf')
DimPlot(integ_obj, reduction='css_umap', group.by='kmeans_cluster', label=T, raster=F) + my_theme + ggtitle('')
dev.off()

png('plots/integ.celltype.css_umap.png', width=6, height=6, res=1000, units='in')
DimPlot(integ_obj, reduction='css_umap', group.by='celltype', label=F, raster=F) + my_theme + ggtitle('')
dev.off()

pdf('plots/integ.celltype.css_umap.pdf')
DimPlot(integ_obj, reduction='css_umap', group.by='celltype', raster=T, label=T) + my_theme + ggtitle('')
dev.off()

##=====================
## counts

## expressed genes
minpct <- 0.1
pctcell_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcf/data/singlecell/integ_bm/2_integ_css/data/pctcells.rna.txt', header=T, row.names=1)
pctcell_vec <- apply(pctcell_data, 1, max)

expressed_genes <- names(pctcell_vec)[which(pctcell_vec > minpct)]
print(length(expressed_genes))

## active peaks
minpct <- 0.02
pctcell_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcf/data/singlecell/integ_bm/2_integ_css/data/pctcells.peak.txt', header=T, row.names=1)
pctcell_vec <- apply(pctcell_data, 1, max)

active_peaks <- names(pctcell_vec)[which(pctcell_vec > minpct)]
print(length(active_peaks))

## rna
# counts
rna_mat <- NULL
for (cluster in levels(integ_obj$kmeans_cluster)){
        print(cluster)

        tmp_cells <- colnames(integ_obj)[which(integ_obj$kmeans_cluster==cluster)]
        tmp_obj <- subset(integ_obj, cells=tmp_cells)
        sumvec <- rowSums(tmp_obj@assays$RNA$counts)

        rna_mat <- cbind(rna_mat, sumvec)
}

colnames(rna_mat) <- levels(integ_obj$kmeans_cluster)
rna_mat <- rna_mat[expressed_genes,]
print(dim(rna_mat))

# qq
colsum_vec <- colSums(rna_mat)
print(colsum_vec)

max_idx <- which.max(colsum_vec)
target_vec <- rna_mat[, max_idx]

rna_qq <- normalize.quantiles.use.target(x=as.matrix(rna_mat), target=target_vec, copy=F)
rownames(rna_qq) <- rownames(rna_mat); colnames(rna_qq) <- colnames(rna_mat)

# log2 norm
log2norm <- function(x){log2(x+1)}
log2mat <- t(apply(rna_qq, 1, log2norm))

out_df <- data.frame(gene=rownames(log2mat), log2mat)
write.table(out_df, gzfile('data/rna.log2norm.txt.gz'), row.names=F, col.names=T, quote=F, sep='\t')

## atac
# counts
atac_mat <- NULL
for (cluster in levels(integ_obj$kmeans_cluster)){
        print(cluster)

        tmp_cells <- colnames(integ_obj)[which(integ_obj$kmeans_cluster==cluster)]
        tmp_obj <- subset(integ_obj, cells=tmp_cells)
        val_mat <- tmp_obj@assays$peaks@counts
        sumvec <- rowSums(val_mat)

        atac_mat <- cbind(atac_mat, sumvec)
}

colnames(atac_mat) <- levels(integ_obj$kmeans_cluster)
atac_mat <- atac_mat[active_peaks,]
print(dim(atac_mat))

# qq
colsum_vec <- colSums(atac_mat)
print(colsum_vec)

max_idx <- which.max(colsum_vec)
target_vec <- atac_mat[, max_idx]

atac_qq <- normalize.quantiles.use.target(x=as.matrix(atac_mat), target=target_vec, copy=F)
rownames(atac_qq) <- rownames(atac_mat); colnames(atac_qq) <- colnames(atac_mat)

# log2 norm
log2norm <- function(x){log2(x+1)}
log2mat <- t(apply(atac_qq, 1, log2norm))

out_df <- data.frame(peak=rownames(log2mat), log2mat)
write.table(out_df, gzfile('data/atac.log2norm.txt.gz'), row.names=F, col.names=T, quote=F, sep='\t')

##=====================
## get promoters

library(GenomicRanges)
library(GenomicFeatures)
library(ChIPseeker)
library(txdbmaker)
library(rtracklayer)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)

## active peaks
minpct <- 0.02
pctcell_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcf/data/singlecell/integ_bm/2_integ_css/data/pctcells.peak.txt', header=T, row.names=1)
pctcell_vec <- apply(pctcell_data, 1, max)

a <- strsplit(names(pctcell_vec), '-')
b  <- matrix(unlist(a), ncol=3, byrow=TRUE)
c <- as.data.frame(b); colnames(c) <- c('chr','start','end')
pctcell_data <- data.frame(c, pctcell=pctcell_vec)
pctcell_data$peak <- paste0(pctcell_data$chr, ':', pctcell_data$start, '-', pctcell_data$end)
names(pctcell_vec) <- pctcell_data$peak

active_peaks <- pctcell_data$peak[which(pctcell_data$pctcell > minpct)]
print(length(active_peaks))

peaks_obj <- pctcell_data[which(pctcell_data$pctcell > minpct), c('chr', 'start', 'end')]
peaks_obj <- makeGRangesFromDataFrame(peaks_obj)

##
gtf <- import('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/genome/cellranger_arc/human_GRCh38/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/genes/genes.gtf')
#gtf <- gtf[gtf$gene_type == 'protein_coding']

gene_map <- unique(data.frame(gene_id = gtf$gene_id, gene_name = gtf$gene_name))
gene_vec <- gene_map$gene_name
names(gene_vec) <- gene_map$gene_id

#
txdb <- makeTxDbFromGRanges(gtf)
peak_anno <- annotatePeak(
        peaks_obj,
        TxDb = txdb,
        tssRegion = c(-2500, 2500)
)

anno_df <- as.data.frame(peak_anno)
anno_df$gene_symbol <- gene_vec[anno_df$geneId]
anno_df$peak <- paste0(anno_df$seqnames, ':', anno_df$start, '-', anno_df$end)

anno_df <- anno_df[, c('peak','gene_symbol','geneId','transcriptId','geneStart','distanceToTSS','annotation')]
anno_df$annotation <- ifelse(grepl('Promoter',anno_df$annotation), 'prom', 'distal')

write.table(anno_df, 'data/peak_anno.txt', col.names=T, row.names=F, quote=F, sep='\t')

##=====================




