#!/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/conda_envs/sc_env/bin/R

library(GenomicRanges)

dir.create('data')
dir.create('plots')


win_size <- '250kb'
min_fdr <- 0.01

##================
## prom pairs
data1 <- read.table('data/prom_pairs.cor.txt', header=T)
data1$fdr <- p.adjust(data1$pval, method='fdr')

data1$label <- ifelse(data1$fdr < min_fdr, 'sig', 'insig')
print(table(data1$label))

write.table(data1, 'data/prom_pairs.cor.sig.txt', col.names=T, row.names=F, quote=F, sep='\t')


## distal pairs
data1 <- read.table(paste0('data/distal_pairs.', win_size, '.cor.txt'), header=T)

data1$prom_fdr <- p.adjust(data1$prom_pval, method='fdr')
data1$gene_fdr <- p.adjust(data1$gene_pval, method='fdr')

prom_idx <- which(data1$prom_fdr < min_fdr)
gene_idx <- which(data1$gene_fdr < min_fdr)
sig_idx <- intersect(prom_idx, gene_idx)

data1$label <- 'insig'
data1$label[sig_idx] <- 'sig'
print(table(data1$label))

write.table(data1, paste0('data/distal_pairs.', win_size, '.cor.sig.txt'), col.names=T, row.names=F, quote=F, sep='\t')

##================
##
prom_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcx3/analysis/v2g_links/data/prom_pairs.cor.sig.txt', header=T)
prom_data <- prom_data[, c('prom_peak','prom_gene','pcc','fdr')]
colnames(prom_data) <- c('peak','gene','pcc','fdr')
prom_data$datatype <- 'prom'

distal_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcx3/analysis/v2g_links/data/distal_pairs.250kb.cor.sig.txt', header=T)
distal_data <- distal_data[, c('distal_peak','prom_gene','gene_pcc','gene_fdr')]
colnames(distal_data) <- c('peak','gene','pcc','fdr')
distal_data$datatype <- 'distal'

pair_data <- rbind(prom_data, distal_data)
df <- do.call(rbind, strsplit(pair_data$peak, '-'))
cor_obj <- GRanges(seqnames=df[,1], ranges = IRanges(start=as.numeric(df[,2]), end=as.numeric(df[,3])))
cor_obj$cor_peak <- pair_data$peak

cor_vec <- pair_data$pcc
names(cor_vec) <- paste0(pair_data$peak, ';', pair_data$gene)

fdr_vec <- pair_data$fdr
names(fdr_vec) <- paste0(pair_data$peak, ';', pair_data$gene)

##
sce2g_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcx3/share/table_s15_v2g.txt', header=T, sep='\t')
print(dim(sce2g_data))

df <- do.call(rbind, strsplit(sce2g_data$Regulatory.element, '[|:-]'))
query_peaks <- paste0(df[,2], '-', df[,3], '-', df[,4])
query_obj <- GRanges(seqnames=df[,2], ranges = IRanges(start=as.numeric(df[,3]), end=as.numeric(df[,4])))
query_obj$query_peak <- query_peaks

##================
## intersect

overlaps <- findOverlaps(cor_obj, query_obj)
peak_data <- data.frame(cor_peak=cor_obj$cor_peak[queryHits(overlaps)], query_peak=query_obj$query_peak[subjectHits(overlaps)])
peak_data <- unique(peak_data)

peak_vec <- peak_data$cor_peak
names(peak_vec) <- peak_data$query_peak

sce2g_data$cor_peak <- peak_vec[query_peaks]

#
sce2g_data$pcc <- cor_vec[paste0(sce2g_data$cor_peak, ';', sce2g_data$TargetGene)]
sce2g_data$fdr <- fdr_vec[paste0(sce2g_data$cor_peak, ';', sce2g_data$TargetGene)]

#
sce2g_data <- sce2g_data[, c('Pheno','Cell.type','LD.proxy','Sentinel','Regulatory.element','cor_peak','TargetGene','E2G.Score','E2G.Score.qnorm','pcc','fdr')]
sce2g_data[is.na(sce2g_data)] <- 'not_avail'

write.table(sce2g_data, 'data/v2g_data.txt', col.names=T, row.names=F, quote=F, sep='\t')

##================
##

library(ggplot2)
library(ggdist)
library(tidyquant)
library(RColorBrewer)

#
df <- sce2g_data[!apply(sce2g_data == 'not_avail', 1, any), ]
df$fdr <- as.numeric(df$fdr)
print(dim(df))
print(table(df$fdr < 0.05))
print(table(df$fdr < 0.05)/nrow(df)*100)

df <- df[, c('cor_peak','TargetGene','pcc','fdr')]
colnames(df) <- c('peak','gene','pcc','fdr')
df <- unique(df)
print(dim(df))
df$datatype <- 'test'

#
pair_data$datatype <- 'all_pairs'
print(dim(pair_data))

##
merged_data <- rbind(df, pair_data)
merged_data$datatype <- factor(merged_data$datatype, levels=rev(c('test','all_pairs')))
merged_data$pcc <- as.numeric(merged_data$pcc)
df$pcc <- as.numeric(df$pcc)

data_colors <- brewer.pal(8, 'Accent')[c(8, 5)]
p1 <- ggplot(data=merged_data, aes(x=datatype, y=pcc, fill=datatype)) +
        ggdist::stat_halfeye(adjust=1, justification=-0.2, .width=0, point_colour=NA, trim=F) +
        geom_boxplot(width=0.2, outlier.color=NA, alpha=0.5) +
        geom_jitter(data = df, aes(x = datatype, y = pcc), width = 0.08, height = 0, size = 1, color = 'black') +
        geom_hline(yintercept=0, linetype='dashed', color='darkgrey') +
        scale_fill_manual(values=data_colors) + ylim(-1, 1) +
        labs(x=NULL, y='PCC') +
        coord_flip() + theme_classic() + theme(legend.position='bottom')

pdf('plots/peak_gene_cor.raincloud_plot.pdf', width=6, height=4, pointsize=3)
plot(p1)
dev.off()

##================






