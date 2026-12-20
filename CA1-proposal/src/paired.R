suppressPackageStartupMessages(library(DESeq2))
root="../SATB2_CA1_IN_EXPANDED_20261102/pseudobulk"
read=function(f) read.delim(f,check.names=F,quote="",comment.char="",stringsAsFactors=F)
tab=function(o,f) write.table(o,paste0("outputs/",f,".tsv"),sep="\t",row.names=F,quote=F)
covar=function(k) read(file.path(root,"audit",paste0("CA1_",k),"ALL12_POPULATION_COVERAGE.tsv"))
readcts=function(k) read(file.path(root,"counts",paste0("CA1_",k,".tsv.gz")))
keys=c("C1","C2","C3","C5","deep_C1_C5")
ar=lapply(keys,readcts); md=lapply(keys,covar)
genes=ar[[1]][1:2]; meta=md[[1]][1:3]
roster=read("../SATB2_SEURAT_INHIBITORY_DESEQ2_PACKAGE_20261109/03_mouse_information/samples_original_full.tsv")
stopifnot(identical(roster[1:3],meta),!anyDuplicated(genes$gene_id),!anyDuplicated(meta$sample),all(table(meta$condition)==6))
ys=lapply(seq_along(ar),function(i){
 y=as.matrix(ar[[i]][-(1:2)]);rownames(y)=genes$gene_id
 stopifnot(identical(ar[[i]][1:2],genes),identical(md[[i]][1:3],meta),identical(colnames(y),meta$sample),all(colSums(y)==md[[i]]$total_UMIs),all(y>=0),is.integer(y))
 y
})
D=ys[[1]]+ys[[4]];S=ys[[2]]+ys[[3]]
covS=read("../SATB2_CA1_EPHYS_PLANNING_20261125/superficial_mouse_coverage.tsv")
stopifnot(identical(D,ys[[5]]),identical(covS[1:3],meta),all(covS$n_nuclei==md[[2]]$n_nuclei+md[[3]]$n_nuclei),all(covS$total_UMIs==colSums(S)),sum(covS$n_nuclei)==10867,sum(md[[5]]$n_nuclei)==8750,all(md[[5]]$n_nuclei==md[[1]]$n_nuclei+md[[4]]$n_nuclei))
id=meta$sequencing_partition=="23HJT3LT4_lanes6_7"
print(table(meta$condition,meta$sequencing_partition))
allct=cbind(D,S)
colnames(allct)=paste0(rep(c("D_","S_"),each=12),meta$sample)
tab(cbind(genes,allct),"counts_24")
sfrozen=read("../SATB2_CA1_EPHYS_PLANNING_20261125/superficial_C2_C3_DESeq2.tsv")
dfrozen=read(file.path(root,"audit/CA1_deep_C1_C5/ALL_RESULTS_STABLE_ID_AUDIT.tsv"))
keep=rowSums(D>=10)>=6 & rowSums(S>=10)>=6
print(c(sum(keep),length(intersect(sfrozen$gene_id,dfrozen$gene_id))))
stopifnot(setequal(genes$gene_id[keep],intersect(sfrozen$gene_id,dfrozen$gene_id)))
info=data.frame(rbind(md[[5]],covS[1:5]),layer=rep(c("Deep","Superficial"),each=12),shared_partition=rep(id,2),row.names=colnames(allct))
for (nm in c("full","shared")){
 ok=if(nm=="full") rep(TRUE,24) else info$shared_partition
 m=info[ok,]; m$mouse=factor(m$sample)
 m$layer=factor(m$layer,levels=c("Deep","Superficial"))
 m$interaction_term=as.numeric(m$layer=="Superficial" & m$condition=="cKO")
 mm=model.matrix(~mouse+layer+interaction_term,m)
 stopifnot(qr(mm)$rank==ncol(mm),all(table(m$mouse,m$layer)==1))
 y=allct[keep,ok]
 dds=DESeqDataSetFromMatrix(y,m,design=~mouse+layer+interaction_term)
 dds=DESeq(dds,sfType="poscounts",minReplicatesForReplace=Inf,parallel=FALSE)
 r=as.data.frame(results(dds,name="interaction_term",independentFiltering=FALSE,alpha=.05))
 r$low95=r$log2FoldChange-qnorm(.975)*r$lfcSE;r$high95=r$log2FoldChange+qnorm(.975)*r$lfcSE
 r=cbind(genes[keep,],r)
 print(c(nrow(r),sum(is.finite(r$pvalue)),sum(r$padj<.05,na.rm=T)))
 print(r[r$gene_symbol %in% c("Ptn","St18","Grid2","Satb2","Lrmp","Ndst4","Trib2","Peg10"),])
 tab(r,paste0("interaction_",nm));tab(cbind(m,size_factor=sizeFactors(dds)),paste0("design_",nm))
 if(nm=="full")tab(cbind(genes[keep,],as.data.frame(counts(dds,normalized=T))),"norm_24")
}
capture.output(sessionInfo(),file="outputs/Session_R.txt")
