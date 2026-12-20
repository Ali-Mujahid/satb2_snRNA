# Run from the unzipped folder. Verify both models against the saved coefficients.
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(limma))
read=function(x) read.delim(paste0("outputs/",x,".tsv"),check.names=FALSE,quote="",comment.char="")
cts=read("counts_24")
y=as.matrix(cts[,-(1:2)]);rownames(y)=cts$gene_id
m=read("design_full");rownames(m)=paste0(substr(m$layer,1,1),"_",m$sample)
stopifnot(identical(rownames(m),colnames(y)), identical(m$sample[1:12],m$sample[13:24]))
y=y[rowSums(y[,1:12]>=10)>=6 & rowSums(y[,13:24]>=10)>=6,]
for (nm in c("full","shared")){
 a=m[if(nm=="full") rep(TRUE,nrow(m)) else m$shared_partition,]
 a$mouse=factor(a$mouse)
 a$layer=factor(a$layer,levels=c("Deep","Superficial"))
 stopifnot(all(a$interaction_term==as.numeric(a$condition=="cKO"&a$layer=="Superficial")))
 d=DESeqDataSetFromMatrix(y[,rownames(a)],a,~mouse+layer+interaction_term)
 d=DESeq(d,sfType="poscounts",minReplicatesForReplace=Inf,parallel=FALSE)
 r=results(d,name="interaction_term",independentFiltering=FALSE,alpha=.05)
 s=read(paste0("interaction_",nm))
 stopifnot(identical(rownames(r),s$gene_id),max(abs(r$log2FoldChange-s$log2FoldChange))<1e-5,max(abs(r$padj-s$padj))<1e-5)
 cat(nm,sum(r$padj<.05),"reproduced\n")
 if(nm=="full")L=log2(1+counts(d,normalized=TRUE))
}
g=factor(m$condition[1:12],levels=c("WT","cKO"))
fit=lmFit(L[,13:24]-L[,1:12],model.matrix(~g))
fit$Amean=rowMeans(L)
tt=topTable(eBayes(fit,trend=TRUE,robust=TRUE),coef=2,number=Inf,sort.by="none")
stopifnot(max(abs(tt$adj.P.Val-read("limma_check")$adj.P.Val))<1e-5)
cat("limma",as.character(packageVersion("limma")),"reproduced\n")

