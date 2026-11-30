# Optional RNA-seq module. Input: raw integer count matrix and sample metadata.
# Usage: Rscript workflow/deseq2.R counts.csv samples.csv baseline later output.csv
# Counts: gene_id, then sample columns. Metadata: sample_id, condition, optional batch.
# This is a generic template, not the original research analysis.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=5) stop('Expected counts samples baseline target output')
count_table <- read.csv(args[1], check.names=FALSE, row.names=1)
meta <- read.csv(args[2], row.names=1)
stopifnot(!anyDuplicated(colnames(count_table)), setequal(colnames(count_table), rownames(meta)))
meta <- meta[colnames(count_table),,drop=FALSE]
stopifnot(all(is.finite(as.matrix(count_table))), all(count_table>=0), all(count_table==round(count_table)))
meta$condition <- factor(meta$condition)
stopifnot(all(c(args[3],args[4]) %in% levels(meta$condition)))
meta$condition <- relevel(meta$condition, ref=args[3])
if('batch' %in% names(meta)) meta$batch <- factor(meta$batch)
design_formula <- if('batch' %in% names(meta) && nlevels(meta$batch)>1) ~batch+condition else ~condition
mm <- model.matrix(design_formula,meta)
if(qr(mm)$rank != ncol(mm)) stop('Confounded design: batch and condition cannot be estimated separately')
if(any(table(meta$condition)<2)) stop('At least two biological samples per condition required by this template')
dds <- DESeqDataSetFromMatrix(round(as.matrix(count_table)),meta,design_formula)
keep <- rowSums(DESeq2::counts(dds)>=10)>=min(3,min(table(meta$condition)))
if(!any(keep)) stop('No genes pass count filter')
dds <- DESeq(dds[keep,])
r <- as.data.frame(results(dds,contrast=c('condition',args[4],args[3])))
r$gene_id <- rownames(r)
r$contrast <- paste0(args[4],'_vs_',args[3])
r$log2fc <- r$log2FoldChange
# Preserve genes filtered out as NA rather than pretending no expression change.
all <- merge(data.frame(gene_id=rownames(count_table)),r,by='gene_id',all.x=TRUE)
all$contrast <- paste0(args[4],'_vs_',args[3])
write.csv(all,args[5],row.names=FALSE)
writeLines(capture.output(sessionInfo()),paste0(args[5],'.session.txt'))
