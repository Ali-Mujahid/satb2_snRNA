suppressPackageStartupMessages(library(limma))
d=read.delim("outputs/norm_24.tsv",check.names=F)
m=read.delim("outputs/design_full.tsv")
a=log2(1+as.matrix(d[,-(1:2)]))
ds=a[,13:24]-a[,1:12]
rownames(ds)=d$gene_id
stopifnot(identical(m$mouse[1:12],m$mouse[13:24]))
g=factor(m$condition[1:12],levels=c("WT","cKO"))
f=lmFit(ds,model.matrix(~g))
f$Amean=rowMeans(a)
f=eBayes(f,robust=T,trend=T)
q=topTable(f,coef=2,number=Inf,sort.by="none",confint=TRUE)
stopifnot(identical(rownames(q),d$gene_id))
write.table(cbind(d[1:2],q),"outputs/limma_check.tsv",row.names=F,sep="\t",quote=F)
v=read.delim("outputs/interaction_full.tsv")
print(table(v$padj<.05,q$adj.P.Val<.05));print(cbind(d[1:2],q)[d$gene_symbol %in% c("Ptn","St18","Grid2","Satb2","Ndst4"),])

