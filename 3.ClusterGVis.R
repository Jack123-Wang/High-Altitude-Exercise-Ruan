
# step1：ClusterGVis ----------------------------------------------------------------

####step1:DEGs获取
data=read_excel("DEGs250710.xlsx")

table(data$type)

data=filter(data,p_val<0.05)

table(data$type)

data=filter(data,type!="diff_Platelet_plain")
data=filter(data,type!="diff_Platelet_plateau")

data$Type1=paste(data$origin,"_sport_",data$Type,sep="")

#plain sport up
data_plain_up=filter(data,Type1=="plain_sport_Up")
gene_counts <- table(data_plain_up$Symbol)
plain_sport_up_4 <- names(gene_counts[gene_counts >= 4])

#plain sport down
data_plain_down=filter(data,Type1=="plain_sport_Down")
gene_counts <- table(data_plain_down$Symbol)
plain_sport_down_4 <- names(gene_counts[gene_counts >= 4])

#plateau sport up
data_plateau_up=filter(data,Type1=="plateau_sport_Up")
gene_counts <- table(data_plateau_up$Symbol)
plateau_sport_up_4 <- names(gene_counts[gene_counts >= 4])

#plain sport down
data_plateau_down=filter(data,Type1=="plateau_sport_Down")
gene_counts <- table(data_plateau_down$Symbol)
plateau_sport_down_4 <- names(gene_counts[gene_counts >= 4])

all_genes <- unique(c(
  plain_sport_up_4,
  plain_sport_down_4,
  plateau_sport_up_4,
  plateau_sport_down_4
))

####step2：scRNA表达矩阵
seurat_integrated<-readRDS("Seurat.rds")
metadata<-seurat_integrated@meta.data
library(Seurat)

table(metadata$predicted.celltype.l1)

Idents(seurat_integrated)<-"predicted.celltype.l1"

#剔除Platelet 细胞对细胞表达矩阵的影响
seurat_integrated1<-subset(seurat_integrated, 
                           cells = WhichCells(object = seurat_integrated, idents = c("B","CD4 T","CD8 T","DC","Mono","Neutrophils","NK")))

metadata<-seurat_integrated1@meta.data
table(metadata$predicted.celltype.l1)
table(metadata$origin)

# 计算每个origin下的基因平均表达水平
avg_exp <- AverageExpression(seurat_integrated, 
                             group.by = c("origin"),
                             assays = "RNA",
                             return.seurat = FALSE)

# 查看结果结构
str(avg_exp)

# 提取RNA表达矩阵
rna_avg_exp <- avg_exp$RNA
rna_avg_exp=as.data.frame(rna_avg_exp)
rna_avg_exp$gene=rownames(rna_avg_exp)

all_genes=as.data.frame(all_genes)
colnames(all_genes)="gene"

rna_avg_exp_select=inner_join(rna_avg_exp,all_genes)

####step3：ClusterGVis
library(ClusterGVis)

rownames(rna_avg_exp_select)=rna_avg_exp_select$gene
rna_avg_exp_select=rna_avg_exp_select[-5]

data=rna_avg_exp_select
data=data[c(2,1,4,3)]
colnames(data)=c("PB","PA","HB",'HA')

# using mfuzz for clustering
# mfuzz
p1=getClusters(data)
p1


ck <- clusterData(data,
                  cluster.method = "mfuzz",
                  cluster.num = 6)

wide=ck[["wide.res"]]
wide=filter(wide,membership>0.35)
ck[["wide.res"]]=wide

table(wide$cluster)

C1=data[filter(wide,cluster==1)$gene,]
C2=data[filter(wide,cluster==2)$gene,]
C3=data[filter(wide,cluster==3)$gene,]
C4=data[filter(wide,cluster==4)$gene,]
C5=data[filter(wide,cluster==5)$gene,]
C6=data[filter(wide,cluster==6)$gene,]

ck[["cluster.list"]][["C1"]]=C1
ck[["cluster.list"]][["C2"]]=C2
ck[["cluster.list"]][["C3"]]=C3
ck[["cluster.list"]][["C4"]]=C4
ck[["cluster.list"]][["C5"]]=C5
ck[["cluster.list"]][["C6"]]=C6


visCluster(object = ck,
           plot.type = "line",
           ncol = 3,
           ms.col = c("white","#cf847a","#ce3b38"),
           add.mline = T)+ theme(
             axis.text = element_text(color = "black", size = 10),     # X轴和Y轴文字设为黑色
             axis.text.y = element_text(size = 10),                    # 保持Y轴标签大小
             legend.position = "right"                                 # 图例位置
           )

# enrich for clusters (富集前5条)
enrich <- enrichCluster(object = ck,
                        OrgDb = org.Hs.eg.db,
                        type = "BP",
                        pvalueCutoff = 0.05,
                        topn = 5,
                        seed = 5201314)

visCluster(object = ck,
           plot.type = "both",
           column_names_rot = 45,
           show_row_dend = F,
           #markGenes = markGenes,
           #markGenes.side = "left",
           genes.gp = c('italic',fontsize = 12,col = "black"),
           annoTerm.data = enrich,
           line.side = "left",
           ctAnno.col=ggsci::pal_d3()(8), #右侧注释条的颜色
           ht.col.list = list(col_range = c(-2, 0, 2), col_color = c("#366b9c", "white","#e3332c")),
           go.col = rep(ggsci::pal_d3()(6),each = 5), #6 指6个clster，5指5个富集条目
           go.size = "pval",
           #annoTerm.mside = "left",
           add.bar = T)

