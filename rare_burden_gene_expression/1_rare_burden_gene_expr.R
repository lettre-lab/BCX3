#!/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/conda_envs/sc_env/bin/R


library(Seurat)
library(Signac)
library(preprocessCore)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(viridis)


dir.create('data')
dir.create('plots')


#
integ_obj <- readRDS('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcf/data/singlecell/integ_bm/2_integ_css/seurat_objects/merged_integ.anno.clean.rds')
DefaultAssay(integ_obj) <- 'RNA'

#
burden_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcx3/share/table_s14_gene_biology.txt', header=T, sep='\t')
traits <- sort(unique(trimws(unlist(strsplit(burden_data$PHENOTYPE, ";")))))
print(length(traits))

#
pctcell_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcf/data/singlecell/integ_bm/2_integ_css/data/pctcells.rna.txt', header=T, row.names=1)
pctcell_df <- data.frame(
        gene = rep(rownames(pctcell_data), times = ncol(pctcell_data)),
        celltype = rep(colnames(pctcell_data), each = nrow(pctcell_data)),
        pctcell = as.vector(as.matrix(pctcell_data))
)

min_pct <- 0.1
pctcell_df <- pctcell_df[which(pctcell_df$pctcell > min_pct),]

pctcell_list <- list()
for (gene in unique(pctcell_df$gene)){
        expressed_celltypes <- pctcell_df$celltype[which(pctcell_df$gene==gene)]
        pctcell_list[[gene]] <- expressed_celltypes
}

##
trait_list <- list(
        PLT='mk',
        MPV='mk',

        RBC='eryth',
        MCV='eryth',
        HCT='eryth',
        MCH='eryth',
        MCHC='eryth',
        RDW='eryth',
        HGB='eryth',

        EOS='eosino',
        BASO='baso',
        LYM='lymph',
        MON='mono',
        NEU='neutro',
        WBC='wbc'
)

state_list <- list(
        hsc = c('HSC','MPP_MyLy','MPP_MkEry','LMPP'),
        eryth = c('BFU_E','CFU_E','ProE','BasoE','PolyE','OrthoE'),
        mk = c('MKP'),
        mono = c('ProMono','CD14Mono','CD16Mono'),
        neutro = c('Early_GMP','GMP'),
        eosino = c('EoBasoP'),
        baso = c('BasoE'),
        lymph = c('CLP','PreProB','VDJ_ProB','Large_PreB','Small_PreB','ImmatureB','MatureB','CD4T','CD8T','NK'),
        wbc = c('CLP','PreProB','VDJ_ProB','Large_PreB','Small_PreB','ImmatureB','MatureB','CD4T','CD8T','NK','ProMono','CD14Mono','CD16Mono','pDC','cDC')
)

##==================
##

df <- data.frame()
for (i in 1:nrow(burden_data)){

        tmp_gene <- burden_data$GENE[i]
        tmp_traits <- unique(trimws(unlist(strsplit(burden_data$PHENOTYPE[i], ';'))))
        if (!tmp_gene %in% rownames(integ_obj)){
                tmp_vec <- c(tmp_gene, paste(tmp_traits, collapse=';'), 'unavailable', 'unavailable', 0)
        } else{
                status_vec <- c()
                for (trait in tmp_traits){
                        query_state <- trait_list[[trait]]
                        trait_celltypes <- state_list[[query_state]]
                        expressed_celltypes <- pctcell_list[[tmp_gene]]

                        status <- ifelse(any(trait_celltypes %in% expressed_celltypes), 'yes', 'no')
                        status_vec <- c(status_vec, status)
                }
                label <- ifelse(any(status_vec %in% 'yes'), 'yes', 'no')
                tmp_vec <- c(tmp_gene, paste(tmp_traits, collapse=';'), paste(status_vec, collapse=';'), label, length(expressed_celltypes))
        }

        df <- rbind(df, tmp_vec)
}

colnames(df) <- c('gene','trait','status','label','ncelltype')
write.table(df, paste0('data/burden_genes.rna_match.txt'), col.names=T, row.names=F, quote=F, sep='\t')


##==================
## counts

rna_counts <- NULL
for (celltype in levels(integ_obj$celltype)){
        print(celltype)

        tmp_cells <- colnames(integ_obj)[which(integ_obj$celltype==celltype)]
        tmp_obj <- subset(integ_obj, cells=tmp_cells)
        sumvec <- rowSums(tmp_obj@assays$RNA@counts)

        rna_counts <- cbind(rna_counts, sumvec)
}

colnames(rna_counts) <- levels(integ_obj$celltype)
print(dim(rna_counts))

# qq
colsum_vec <- colSums(rna_counts)
print(colsum_vec)

max_idx <- which.max(colsum_vec)
target_vec <- rna_counts[, max_idx]

rna_qq <- normalize.quantiles.use.target(x=as.matrix(rna_counts), target=target_vec, copy=F)
rownames(rna_qq) <- rownames(rna_counts); colnames(rna_qq) <- colnames(rna_counts)

# 
tpm_mat <- t(t(rna_qq)/ colSums(rna_qq)) * 1e6
log2tpm_mat <- log2(tpm_mat + 1)

get_zscore <- function(x){(x - mean(x)) /sd(x)}
zscore_mat <- t(apply(tpm_mat, 1, get_zscore))

##==================
##

summary(as.numeric(df$ncelltype))
sub_df <- df[which(df$label=='yes' & as.numeric(df$ncelltype) <= 30),] # omit ubiquitously expressed genes

# trait map
trait_data <- NULL
for (i in 1:nrow(sub_df)){

        tmp_traits <- trimws(unlist(strsplit(sub_df$trait[i],';')))
        tmp_vec <- c()
        for (j in traits){
                flag <- ifelse(j %in% tmp_traits, 1, 0)
                tmp_vec <- c(tmp_vec, flag)
        }

        trait_data <- rbind(trait_data, tmp_vec)
}

rownames(trait_data) <- sub_df$gene
colnames(trait_data) <- traits

# order
tmp_zscores <- zscore_mat[rownames(trait_data),]

d <- dist(trait_data, method='euclidean')
hc <- hclust(d, method='complete')
gene_order <- rownames(trait_data)[hc$order]
tmp_zscores <- tmp_zscores[gene_order,]

#
nlength <- 100
heatmap_colors <- rev(colorRampPalette(brewer.pal(11, 'RdBu'))(nlength))
min_val <- -2
max_val <- 2

pdf('plots/burden_genes.expressed.zscore.heatmap.pdf', height=8, width=8, pointsize=3)
pheatmap(
        tmp_zscores, color= heatmap_colors,
        cluster_rows=F, cluster_cols=F,
        show_colnames=T, show_rownames=T,
        breaks=seq(min_val, max_val, length.out=nlength),
        border_color = NA, legend=T
)
dev.off()

##
order_data <- trait_data[gene_order,]
binary_colors <- c('white', brewer.pal(8, 'Accent')[5])

pdf('plots/trait_map.expressed.heatmap.pdf', height=8, width=5, pointsize=3)
pheatmap(
        order_data, color= binary_colors,
        cluster_rows=F, cluster_cols=T,
        show_colnames=T, show_rownames=T,
        border_color=NA
)
dev.off()

##==================
## compute enrichment

#
burden_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcx3/share/table_s14_gene_biology.txt', header=T, sep='\t')
traits <- sort(unique(trimws(unlist(strsplit(burden_data$PHENOTYPE, ';')))))
print(length(traits))

#
pctcell_data <- read.table('/lab-share/Hem-Sankaran-e2/Public/projects/ajlee/projects/bcf/data/singlecell/integ_bm/2_integ_css/data/pctcells.rna.txt', header=T, row.names=1)
pctcell_df <- data.frame(
        gene = rep(rownames(pctcell_data), times = ncol(pctcell_data)),
        celltype = rep(colnames(pctcell_data), each = nrow(pctcell_data)),
        pctcell = as.vector(as.matrix(pctcell_data))
)

min_pct <- 0.1
pctcell_df <- pctcell_df[which(pctcell_df$pctcell > min_pct),]

pctcell_list <- list()
for (gene in unique(pctcell_df$gene)){
        expressed_celltypes <- pctcell_df$celltype[which(pctcell_df$gene==gene)]
        pctcell_list[[gene]] <- expressed_celltypes
}

pctcell_vec <- apply(pctcell_data, 1, max)
expressed_genes <- names(pctcell_vec)[which(pctcell_vec > min_pct)]
print(length(expressed_genes))

#
print(nrow(burden_data))
burden_data <- burden_data[which(burden_data$GENE %in% rownames(pctcell_data)),]
print(nrow(burden_data))

#
trait_list <- list(
        RBC='eryth',
        HGB='eryth',
        HCT='eryth',
        MCV='eryth',
        MCH='eryth',
        MCHC='eryth',
        RDW='eryth',
        PLT='mk',
        MPV='mk',
        MON='mono',
        NEU='neutro',
        EOS='eosino',
        BASO='baso',
        LYM='lymph',
        WBC='wbc_specific'
)

state_list <- list(
        hsc = c('HSC','MPP_MyLy','MPP_MkEry','LMPP'),
        eryth = c('BFU_E','CFU_E','ProE','BasoE','PolyE','OrthoE'),
        mk = c('MKP'),
        mono = c('ProMono','CD14Mono','CD16Mono'),
        neutro = c('Early_GMP','GMP'),
        eosino = c('EoBasoP'),
        baso = c('BasoE'),
        lymph = c('CLP','PreProB','VDJ_ProB','Large_PreB','Small_PreB','ImmatureB','MatureB','CD4T','CD8T','NK'),
        wbc_specific = c('CLP','PreProB','VDJ_ProB','Large_PreB','Small_PreB','ImmatureB','MatureB','CD4T','CD8T','NK','ProMono','CD14Mono','CD16Mono','pDC','cDC')
)

##==================
## expressed genes

# true set
test_data <- data.frame()
for (i in 1:nrow(burden_data)){
        tmp_traits <- unique(trimws(unlist(strsplit(burden_data$PHENOTYPE[i], ';'))))
        tmp_gene <- burden_data$GENE[i]
        for (trait in tmp_traits){
                tmp_vec <- c(tmp_gene, trait)
                trait_celltypes <- state_list[[trait_list[[trait]]]]
                expressed_celltypes <- pctcell_list[[tmp_gene]]

                status <- ifelse(any(trait_celltypes %in% expressed_celltypes), 'yes', 'no')

                tmp_vec <- c(tmp_gene, trait, status)
                test_data <- rbind(test_data, tmp_vec)
        }
}
colnames(test_data) <- c('burden_gene','trait','status')
true_set_rate <- length(which(test_data$status=='yes')) / nrow(test_data) * 100
print(true_set_rate)

# random
niter <- 3000
rand_data <- data.frame()
for (idx in 1:niter){
        #print(idx)

        tmp_data <- data.frame()
        for (i in 1:nrow(burden_data)){
                nsample <- length(unique(trimws(unlist(strsplit(burden_data$PHENOTYPE[i], ';')))))
                tmp_traits <- sample(traits, size=nsample, replace=T)

                tmp_gene <- sample(expressed_genes)[1]
                for (trait in tmp_traits){
                        tmp_vec <- c(tmp_gene, trait)
                        trait_celltypes <- state_list[[trait_list[[trait]]]]
                        expressed_celltypes <- pctcell_list[[tmp_gene]]

                        status <- ifelse(any(trait_celltypes %in% expressed_celltypes), 'yes', 'no')

                        tmp_vec <- c(tmp_gene, trait, status)
                        tmp_data <- rbind(tmp_data, tmp_vec)
                }
        }
        colnames(tmp_data) <- c('burden_gene','trait','status')
        match_rate <- length(which(tmp_data$status=='yes')) / nrow(tmp_data) * 100

        rand_data <- rbind(rand_data, c(idx, match_rate, 'rand'))
}

colnames(rand_data) <- c('idx','match_rate','datatype')
rand_data$match_rate <- as.numeric(rand_data$match_rate)
print(table(rand_data$match_rate > true_set_rate))
print(table(rand_data$match_rate > true_set_rate)/niter)


## plot
den_line <- density(rand_data$match_rate, adjust=2, n=1000, from=min(rand_data$match_rate), to=max(rand_data$match_rate))

pdf(paste0('plots/matched_celltype.expressed_genes.dense_hist.pdf'), width=5, height=3, pointsize=3)
hist(rand_data$match_rate, breaks=60, freq=F, xlim=c(min(c(rand_data$match_rate), true_set_rate)-20, max(c(rand_data$match_rate), true_set_rate)+20), col='darkgrey', xlab='Fraction of burden genes expressed in relevant celltype', main=NULL)
lines(den_line, col='darkgrey', lwd=1)
abline(v=mean(rand_data$match_rate), col='darkgrey', lwd=1, lty='dashed')
abline(v=true_set_rate, col='darkorange', lwd=1, lty='dashed')
dev.off()

##==================





