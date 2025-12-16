
seurat_integrated_B<-readRDS("../../seurat_integrated_B_241022.rds")

# step1 -------------------------------------------------------------------
#UMAP分布图
DimPlot(seurat_integrated_B, 
        reduction = 'umap',
        cols=c("#7aa6dc","#cd534c","#efc000","#8e7700","#003c67"),
        label = TRUE,
        group.by="subtype",repel=T)+ 
  NoLegend()

#Dotplot亚群marker
seurat_integrated_B@meta.data$subtype<-factor(seurat_integrated_B@meta.data$subtype,
                                              levels=c("B naive","B intermediate","B memory","Plasmablast"))

DotPlot(seurat_integrated_B,features=c("MS4A1","FCER2","TCL1A","IL4R","IGHM","IGHD",
                                       "AIM2","TNFRSF13B","CD27",
                                       "IGHA1","IGHG1","TNFRSF17","TNFRSF7","CD38"),
        group.by="subtype")+
  coord_flip()+
  scale_color_gradientn(colors =c("#7aa6dc","#7aa6dc","white","#cd534c","#cd534c"))+
  scale_size_continuous(range=c(0.5,6))+
  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  labs(x="",y="")

# step2：细胞密度图 -------------------------------------------------------------

library(viridis)
library(ggpointdensity)
umap<-cbind(Embeddings(object=seurat_integrated_B@reductions[["umap"]]),FetchData(seurat_integrated_B,"subtype"),FetchData(seurat_integrated_B,"origin"))
umap_plain_before<-filter(umap,origin=="plain_before")
umap_plateau_before<-filter(umap,origin=="plateau_before")
umap_plain_after<-filter(umap,origin=="plain_after")
umap_plateau_after<-filter(umap,origin=="plateau_after")

p1<-ggplot(umap_plain_before,aes(x=umap_1,y=umap_2))+
  geom_pointdensity(size=1.5)+
  scale_color_gradientn(colors = c("#7aa6dc","#fafbb0","#cd534c"))+
  
  theme_bw()+labs(title="Plain_before")+
  theme_classic()+
  theme(legend.position = 'none')+theme(axis.text = element_text(size=12,color="black"),
                                        axis.title = element_text(size=14,color="black"),
                                        plot.title        = element_text(hjust = 0.5, face = "bold", size = 14)
  )
p2<-ggplot(umap_plain_after,aes(x=umap_1,y=umap_2))+
  geom_pointdensity(size=1.5)+
  scale_color_gradientn(colors = c("#7aa6dc","#fafbb0","#cd534c"))+
  
  theme_bw()+labs(title="Plain_after")+
  theme_classic()+
  theme(legend.position = 'none')+theme(axis.text = element_text(size=12,color="black"),
                                        axis.title = element_text(size=14,color="black"),
                                        plot.title        = element_text(hjust = 0.5, face = "bold", size = 14)
  )

p3<-ggplot(umap_plateau_before,aes(x=umap_1,y=umap_2))+
  geom_pointdensity(size=1.5)+
  scale_color_gradientn(colors = c("#7aa6dc","#fafbb0","#cd534c"))+
  theme_bw()+labs(title="Plateau_before")+
  theme_classic()+
  theme(legend.position = 'none')+theme(axis.text = element_text(size=12,color="black"),
                                        axis.title = element_text(size=14,color="black"),
                                        plot.title        = element_text(hjust = 0.5, face = "bold", size = 14)
  )

p4<-ggplot(umap_plateau_after,aes(x=umap_1,y=umap_2))+
  geom_pointdensity(size=1.5)+
  scale_color_gradientn(colors = c("#7aa6dc","#fafbb0","#cd534c"))+
  theme_bw()+labs(title="Plateau_after")+
  theme_classic()+
  theme(legend.position = 'none')+theme(axis.text = element_text(size=12,color="black"),
                                        axis.title = element_text(size=14,color="black"),
                                        plot.title        = element_text(hjust = 0.5, face = "bold", size = 14)
  )

library(patchwork)
p5|p1|p2|p3|p4

p1+p3+plot_layout(ncol = 2)

# step3:计数 ----------------------------------------------------------------
metadata<-seurat_integrated_B@meta.data
table(metadata$subtype)

library(dplyr)
number<-NA
#c("B naive","B intermediate","B memory","Plasmablast")
for(i in 1:4){
  a<-filter(metadata,people==i)
  b1<-cbind(nrow(filter(a,origin=="plain_before" & subtype=="B naive"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & subtype=="B intermediate"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & subtype=="B memory"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & subtype=="Plasmablast"))/nrow(filter(a,origin=="plain_before")))
  b1
  b2<-cbind(nrow(filter(a,origin=="plain_after" & subtype=="B naive"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & subtype=="B intermediate"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & subtype=="B memory"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & subtype=="Plasmablast"))/nrow(filter(a,origin=="plain_after")))
  b2
  b3<-cbind(nrow(filter(a,origin=="plateau_before" & subtype=="B naive"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & subtype=="B intermediate"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & subtype=="B memory"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & subtype=="Plasmablast"))/nrow(filter(a,origin=="plateau_before")))
  b3
  b4<-cbind(nrow(filter(a,origin=="plateau_after" & subtype=="B naive"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & subtype=="B intermediate"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & subtype=="B memory"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & subtype=="Plasmablast"))/nrow(filter(a,origin=="plateau_after")))
  b<-rbind(b1,b2,b3,b4)
  b<-as.data.frame(b)
  
  colnames(b)<-c("B naive","B intermediate","B memory","Plasmablast")
  b$type<-c("plain_before","plain_after","plateau_before","plateau_after")
  b$people<-unique(metadata$people)[i]
  #b<-filter(b,cellnumber>0)
  number<-rbind(number,b)
}
number<-na.omit(number)

number_m=reshape2::melt(number)
colnames(number_m)<-c("Type","people","variable","percent")
number_m$Type<-str_replace_all(number_m$Type,"plain_before","PB")
number_m$Type<-str_replace_all(number_m$Type,"plateau_before","HB")
number_m$Type<-str_replace_all(number_m$Type,"plain_after","PA")
number_m$Type<-str_replace_all(number_m$Type,"plateau_after","HA")
number_m$Type<-factor(number_m$Type,levels=c("PB","PA","HB","HA"))

average_values= number_m %>%
  group_by(variable,Type) %>%
  summarise(avg_percent = mean(percent))

ggplot(number_m,aes(x=Type,y=percent,fill=Type))+
  geom_violin(scale = 'width')+
  geom_line(average_values,mapping=aes(x=Type,y=avg_percent,group=variable))+
  stat_boxplot(geom="errorbar",width=0.1,size=0.5)+
  stat_summary(mapping=aes(group=Type),                      ##设置分组列
               fun="mean",                                   ##箱线图添加均值使用的公式mean
               geom="point",size=3,fill="white",    ##均值图形的设置
               position=position_dodge(0.8))+
  theme_bw()+theme_classic()+
  labs(x="",y="Percent")+facet_wrap(variable ~ .,scales = "free",nrow = 2)+
  theme(axis.text.x = element_text(colour = 'black',size=10),axis.text.y = element_text(colour = 'black',size=10),
        legend.title = element_blank(),legend.position = 'none')+scale_fill_manual(values = c("#ce534b","#f5bdb6","#7ba6db","#d5e0f3"))

# step4：火山图 ---------------------------------------------------------------

table(seurat_integrated_B@meta.data$subtype)

B_naive_single <- subset(seurat_integrated_B, subtype=="B naive")
B_inter_single <- subset(seurat_integrated_B, subtype=="B intermediate")
B_memory_single <- subset(seurat_integrated_B, subtype=="B memory")
B_plasma_single <- subset(seurat_integrated_B, subtype=="Plasmablast")

nrow(B_naive_single@meta.data)
nrow(B_inter_single@meta.data)
nrow(B_memory_single@meta.data)
nrow(B_plasma_single@meta.data)

DefaultAssay(B_naive_single) <- "RNA"
DefaultAssay(B_inter_single) <- "RNA"
DefaultAssay(B_memory_single) <- "RNA"
DefaultAssay(B_plasma_single) <- "RNA"

B_naive_single <- JoinLayers(B_naive_single) 
B_inter_single <- JoinLayers(B_inter_single) 
B_memory_single <- JoinLayers(B_memory_single) 
B_plasma_single <- JoinLayers(B_plasma_single) 

diff_B_naive_plain <- FindMarkers(B_naive_single, min.pct = 0.1, 
                                  logfc.threshold = 0.1,
                                  group.by = "origin",
                                  ident.1 ="plain_after",
                                  ident.2="plain_before")
diff_B_naive_plain$type<-"diff_B_naive_plain"
diff_B_naive_plain$Symbol<-rownames(diff_B_naive_plain)


diff_B_naive_plateau <- FindMarkers(B_naive_single, min.pct = 0.1, 
                                    logfc.threshold = 0.1,
                                    group.by = "origin",
                                    ident.1 ="plateau_after",
                                    ident.2="plateau_before")
diff_B_naive_plateau$type<-"diff_B_naive_plateau"
diff_B_naive_plateau$Symbol<-rownames(diff_B_naive_plateau)

diff_B_inter_plain <- FindMarkers(B_inter_single, min.pct = 0.1, 
                                  logfc.threshold = 0.1,
                                  group.by = "origin",
                                  ident.1 ="plain_after",
                                  ident.2="plain_before")
diff_B_inter_plain$type<-"diff_B_inter_plain"
diff_B_inter_plain$Symbol<-rownames(diff_B_inter_plain)

diff_B_inter_plateau <- FindMarkers(B_inter_single, min.pct = 0.1, 
                                    logfc.threshold = 0.1,
                                    group.by = "origin",
                                    ident.1 ="plateau_after",
                                    ident.2="plateau_before")
diff_B_inter_plateau$type<-"diff_B_inter_plateau"
diff_B_inter_plateau$Symbol<-rownames(diff_B_inter_plateau)

diff_B_memory_plain <- FindMarkers(B_memory_single, min.pct = 0.1, 
                                   logfc.threshold = 0.1,
                                   group.by = "origin",
                                   ident.1 ="plain_after",
                                   ident.2="plain_before")
diff_B_memory_plain$type<-"diff_B_memory_plain"
diff_B_memory_plain$Symbol<-rownames(diff_B_memory_plain)

diff_B_memory_plateau <- FindMarkers(B_memory_single, min.pct = 0.1, 
                                     logfc.threshold = 0.1,
                                     group.by = "origin",
                                     ident.1 ="plateau_after",
                                     ident.2="plateau_before")
diff_B_memory_plateau$type<-"diff_B_memory_plateau"
diff_B_memory_plateau$Symbol<-rownames(diff_B_memory_plateau)

diff_B_plasma_plain <- FindMarkers(B_plasma_single, min.pct = 0.1, 
                                   logfc.threshold = 0.1,
                                   group.by = "origin",
                                   ident.1 ="plain_after",
                                   ident.2="plain_before")
diff_B_plasma_plain$type<-"diff_B_plasma_plain"
diff_B_plasma_plain$Symbol<-rownames(diff_B_plasma_plain)


diff_B_plasma_plateau <- FindMarkers(B_plasma_single, min.pct = 0.1, 
                                     logfc.threshold = 0.1,
                                     group.by = "origin",
                                     ident.1 ="plateau_after",
                                     ident.2="plateau_before")
diff_B_plasma_plateau$type<-"diff_B_plasma_plateau"
diff_B_plasma_plateau$Symbol<-rownames(diff_B_plasma_plateau)


total<-rbind(diff_B_naive_plain,diff_B_naive_plateau,
             diff_B_inter_plain,diff_B_inter_plateau,
             diff_B_memory_plain,diff_B_memory_plateau,
             diff_B_plasma_plain,diff_B_plasma_plateau)

###plain
total_plain<-total %>% filter(grepl("plain",type))

table(total_plain$type)
unique(total_plain$type)
total_plain$type=factor(total_plain$type,levels=rev(unique(total_plain$type)))

total_Up<-filter(total_plain,avg_log2FC>0,p_val<0.05)
total_Down<-filter(total_plain,avg_log2FC<0,p_val<0.05)
total_Nonsig<-filter(total_plain,p_val>0.05)
total_Up$Type<-"Up"
total_Down$Type<-"Down"
total_Nonsig$Type<-"Nonsig"

mycol <- rev(c("#0073c3","#efc000", "#868686", "#ce534b"))

dfcol<-data.frame(x=c(1:4),
                  y=0,
                  label=unique(total_plain$type))

p1=ggplot() +
  geom_jitter(data = total_Nonsig,
              aes(x = type, y = avg_log2FC),
              color = "grey",
              size = 0.3,
              width = 0.4) +
  geom_jitter(data = total_Up,
              aes(x = type, y = avg_log2FC),
              color = "#DE6653", # Red for up-regulated
              size = 0.3,
              width = 0.4) +
  geom_jitter(data = total_Down,
              aes(x = type, y = avg_log2FC),
              color = "#4C8EC9", # Blue for down-regulated
              size = 0.3,
              width = 0.4) +
  ylim(-1, 1) +
  geom_tile(data = dfcol,
            aes(x = x, y = y),
            height = 0.2,
            fill = mycol,  # Ensure mycol is correctly assigned with corresponding colors
            size = 0.7,
            color = "black",
            alpha = 1,
            show.legend = FALSE) +
  theme_bw() +
  labs(x = "", y = "Average log2FoldChange", title = "Plain exercise") +
  theme(
    panel.border = element_blank(),          # Remove all borders
    axis.line = element_line(color = "black"), # Add bottom X-axis line
    axis.ticks.x = element_line(color = "black"), # Add X-axis ticks
    axis.ticks.y = element_blank(),            # Remove Y-axis ticks
    panel.grid = element_blank(),               # Remove gridlines
    axis.title.x = element_text(size = 12, color = "black"),  # X-axis text (size 10, black)
    axis.text.x = element_text(size=10,color="black"),
    axis.text.y = element_blank(),
    axis.line.y = element_blank(),
    plot.title = element_text(
      hjust = 0.5,  # Center the title
      face = "bold",  # Make it bold
      size = 14  # Optional: increase title size
    ))+coord_flip()

p1


#统计上下调分别变化的基因
total_plain<-filter(total_plain,p_val<0.05)
table(total_plain$type)
total_Up<-filter(total_plain,avg_log2FC>0)
total_Down<-filter(total_plain,avg_log2FC<0)
total_Up$Change<-"Up"
total_Down$Change<-"Down"
total_plain<-rbind(total_Up,total_Down)

Num_Up<-as.data.frame(table(total_Up$type))
Num_Up$Type="Up"
Num_Down<-as.data.frame(table(total_Down$type))
Num_Down$Type="Down"
Num_Down

Num<-rbind(Num_Up,Num_Down)

Num$Var1=rep(c("Plasmablast","B_memory","B_inter","B_naive"),2)
Num$Var1<-factor(Num$Var1,levels=rev(c("B_naive","B_inter","B_memory","Plasmablast")))

p2=ggplot(Num, aes(x = Freq, y = Var1, fill = Type)) +
  geom_bar(stat = "identity", position = "identity", aes(x = ifelse(Type == "Up", Freq, -Freq)),color="black") +
  labs(x = "Number of Differential genes", y = "", title = "") +
  theme_classic()+
  geom_vline(xintercept = 0,linetype="dashed")+
  scale_fill_manual(values = c("#4C8EC9","#DE6653"))+
  theme(axis.text.x = element_text(size=10,color="black"),
        axis.title.x = element_text(size=12,color="black"),
        axis.text.y = element_text(size=10,color="black"))+
  theme(axis.text.x = element_text(size = 10, color = "black"),
        #axis.text.y = element_blank(),  # 隐藏 Y 轴标签
        axis.ticks.y = element_blank(),  # 隐藏 Y 轴刻度
        axis.line.y = element_blank())

p1|p2

###plateau
total_plateau<-total %>% filter(grepl("plateau",type))

table(total_plateau$type)
unique(total_plateau$type)
total_plateau$type=factor(total_plateau$type,levels=rev(unique(total_plateau$type)))

total_Up<-filter(total_plateau,avg_log2FC>0,p_val<0.05)
total_Down<-filter(total_plateau,avg_log2FC<0,p_val<0.05)
total_Nonsig<-filter(total_plateau,p_val>0.05)
total_Up$Type<-"Up"
total_Down$Type<-"Down"
total_Nonsig$Type<-"Nonsig"

mycol <- rev(c("#0073c3","#efc000", "#868686", "#ce534b"))

dfcol<-data.frame(x=c(1:4),
                  y=0,
                  label=unique(total_plateau$type))

p3=ggplot() +
  geom_jitter(data = total_Nonsig,
              aes(x = type, y = avg_log2FC),
              color = "grey",
              size = 0.3,
              width = 0.4) +
  geom_jitter(data = total_Up,
              aes(x = type, y = avg_log2FC),
              color = "#DDAE57", # Red for up-regulated
              size = 0.3,
              width = 0.4) +
  geom_jitter(data = total_Down,
              aes(x = type, y = avg_log2FC),
              color = "#4EA06B", # Blue for down-regulated
              size = 0.3,
              width = 0.4) +
  ylim(-1, 1) +
  geom_tile(data = dfcol,
            aes(x = x, y = y),
            height = 0.2,
            fill = mycol,  # Ensure mycol is correctly assigned with corresponding colors
            size = 0.7,
            color = "black",
            alpha = 1,
            show.legend = FALSE) +
  theme_bw() +
  labs(x = "", y = "Average log2FoldChange", title = "Plateau exercise") +
  theme(
    panel.border = element_blank(),          # Remove all borders
    axis.line = element_line(color = "black"), # Add bottom X-axis line
    axis.ticks.x = element_line(color = "black"), # Add X-axis ticks
    axis.ticks.y = element_blank(),            # Remove Y-axis ticks
    panel.grid = element_blank(),               # Remove gridlines
    axis.title.x = element_text(size = 12, color = "black"),  # X-axis text (size 10, black)
    axis.text.x = element_text(size=10,color="black"),
    axis.text.y = element_blank(),
    axis.line.y = element_blank(),
    plot.title = element_text(
      hjust = 0.5,  # Center the title
      face = "bold",  # Make it bold
      size = 14  # Optional: increase title size
    ))+coord_flip()

p3


#统计上下调分别变化的基因
total_plateau<-filter(total_plateau,p_val<0.05)
table(total_plateau$type)
total_Up<-filter(total_plateau,avg_log2FC>0)
total_Down<-filter(total_plateau,avg_log2FC<0)
total_Up$Change<-"Up"
total_Down$Change<-"Down"
total_plateau<-rbind(total_Up,total_Down)

Num_Up<-as.data.frame(table(total_Up$type))
Num_Up$Type="Up"
Num_Down<-as.data.frame(table(total_Down$type))
Num_Down$Type="Down"
Num_Down
Num2<-rbind(Num_Up,Num_Down)

Num2$Var1=rep(c("Plasmablast","B_memory","B_inter","B_naive"),2)
Num2$Var1<-factor(Num2$Var1,levels=rev(c("B_naive","B_inter","B_memory","Plasmablast")))

p4=ggplot(Num2, aes(x = Freq, y = Var1, fill = Type)) +
  geom_bar(stat = "identity", position = "identity", aes(x = ifelse(Type == "Up", Freq, -Freq)),color="black") +
  labs(x = "Number of Differential genes", y = "", title = "") +
  theme_classic()+
  geom_vline(xintercept = 0,linetype="dashed")+
  scale_fill_manual(values = c("#4EA06B","#DDAE57"))+
  theme(axis.text.x = element_text(size=10,color="black"),
        axis.title.x = element_text(size=12,color="black"),
        axis.text.y = element_text(size=10,color="black"))+
  theme(axis.text.x = element_text(size = 10, color = "black"),
        #axis.text.y = element_blank(),  # 隐藏 Y 轴标签
        axis.ticks.y = element_blank(),  # 隐藏 Y 轴刻度
        axis.line.y = element_blank())

p3|p4
(p1|p2)/(p3|p4)

#统计上下调分别变化的基因
table(total$type)
total_Up<-filter(total,avg_log2FC>0)
total_Down<-filter(total,avg_log2FC<0)
total_Up$Change<-"Up"
total_Down$Change<-"Down"
total<-rbind(total_Up,total_Down)
table(total_Up$type)
table(total_Down$type)

library(clusterProfiler)
library(org.Hs.eg.db)
set.seed(12345)


# step5：差异分析 --------------------------------------------------------------
table(seurat_integrated_B@meta.data$subtype)

B_naive_single <- subset(seurat_integrated_B, subtype=="B naive")
B_inter_single <- subset(seurat_integrated_B, subtype=="B intermediate")
B_memory_single <- subset(seurat_integrated_B, subtype=="B memory")
B_plasma_single <- subset(seurat_integrated_B, subtype=="Plasmablast")

nrow(B_naive_single@meta.data)
nrow(B_inter_single@meta.data)
nrow(B_memory_single@meta.data)
nrow(B_plasma_single@meta.data)

DefaultAssay(B_naive_single) <- "RNA"
DefaultAssay(B_inter_single) <- "RNA"
DefaultAssay(B_memory_single) <- "RNA"
DefaultAssay(B_plasma_single) <- "RNA"

B_naive_single <- JoinLayers(B_naive_single) 
B_inter_single <- JoinLayers(B_inter_single) 
B_memory_single <- JoinLayers(B_memory_single)
B_plasma_single <- JoinLayers(B_plasma_single) 

diff_B_naive_plain <- FindMarkers(B_naive_single, min.pct = 0.1, 
                                  logfc.threshold = 0.1,
                                  group.by = "origin",
                                  ident.1 ="plain_after",
                                  ident.2="plain_before")
diff_B_naive_plain$type<-"diff_B_naive_plain"
diff_B_naive_plain$Symbol<-rownames(diff_B_naive_plain)


diff_B_naive_plateau <- FindMarkers(B_naive_single, min.pct = 0.1, 
                                    logfc.threshold = 0.1,
                                    group.by = "origin",
                                    ident.1 ="plateau_after",
                                    ident.2="plateau_before")
diff_B_naive_plateau$type<-"diff_B_naive_plateau"
diff_B_naive_plateau$Symbol<-rownames(diff_B_naive_plateau)

diff_B_inter_plain <- FindMarkers(B_inter_single, min.pct = 0.1, 
                                  logfc.threshold = 0.1,
                                  group.by = "origin",
                                  ident.1 ="plain_after",
                                  ident.2="plain_before")
diff_B_inter_plain$type<-"diff_B_inter_plain"
diff_B_inter_plain$Symbol<-rownames(diff_B_inter_plain)

diff_B_inter_plateau <- FindMarkers(B_inter_single, min.pct = 0.1, 
                                    logfc.threshold = 0.1,
                                    group.by = "origin",
                                    ident.1 ="plateau_after",
                                    ident.2="plateau_before")
diff_B_inter_plateau$type<-"diff_B_inter_plateau"
diff_B_inter_plateau$Symbol<-rownames(diff_B_inter_plateau)

diff_B_memory_plain <- FindMarkers(B_memory_single, min.pct = 0.1, 
                                   logfc.threshold = 0.1,
                                   group.by = "origin",
                                   ident.1 ="plain_after",
                                   ident.2="plain_before")
diff_B_memory_plain$type<-"diff_B_memory_plain"
diff_B_memory_plain$Symbol<-rownames(diff_B_memory_plain)

diff_B_memory_plateau <- FindMarkers(B_memory_single, min.pct = 0.1, 
                                     logfc.threshold = 0.1,
                                     group.by = "origin",
                                     ident.1 ="plateau_after",
                                     ident.2="plateau_before")
diff_B_memory_plateau$type<-"diff_B_memory_plateau"
diff_B_memory_plateau$Symbol<-rownames(diff_B_memory_plateau)

diff_B_plasma_plain <- FindMarkers(B_plasma_single, min.pct = 0.1, 
                                   logfc.threshold = 0.1,
                                   group.by = "origin",
                                   ident.1 ="plain_after",
                                   ident.2="plain_before")
diff_B_plasma_plain$type<-"diff_B_plasma_plain"
diff_B_plasma_plain$Symbol<-rownames(diff_B_plasma_plain)


diff_B_plasma_plateau <- FindMarkers(B_plasma_single, min.pct = 0.1, 
                                     logfc.threshold = 0.1,
                                     group.by = "origin",
                                     ident.1 ="plateau_after",
                                     ident.2="plateau_before")
diff_B_plasma_plateau$type<-"diff_B_plasma_plateau"
diff_B_plasma_plateau$Symbol<-rownames(diff_B_plasma_plateau)

total<-rbind(diff_B_naive_plain,diff_B_naive_plateau,
             diff_B_inter_plain,diff_B_inter_plateau,
             diff_B_memory_plain,diff_B_memory_plateau,
             diff_B_plasma_plain,diff_B_plasma_plateau)

total<-filter(total,p_val<0.05)

#统计上下调分别变化的基因
table(total$type)
total_Up<-filter(total,avg_log2FC>0)
total_Down<-filter(total,avg_log2FC<0)
total_Up$Change<-"Up"
total_Down$Change<-"Down"
total<-rbind(total_Up,total_Down)
table(total_Up$type)
table(total_Down$type)

library(clusterProfiler)
set.seed(12345)

#用enrichGO富集所有GO BP条目，挑选后呈现
go_all_total<-NA
for(i in 1:8){
  a<-filter(total,type==unique(total$type)[i])
  a_Up<-filter(a,avg_log2FC>0)
  a_Down<-filter(a,avg_log2FC<0)
  
  geneDEG_Up <- a_Up$Symbol
  geneDEG_Down <- a_Down$Symbol
  
  res_go_Up <- enrichGO(gene = geneDEG_Up,  
                        OrgDb = org.Hs.eg.db,  
                        keyType = 'SYMBOL',  
                        ont = 'BP',  
                        pAdjustMethod = 'fdr',  
                        pvalueCutoff = 0.05,  
                        qvalueCutoff = 1,  
                        readable = FALSE)
  
  res_go_Down <- enrichGO(gene = geneDEG_Down,  
                          OrgDb = org.Hs.eg.db,  
                          keyType = 'SYMBOL',  
                          ont = 'BP',  
                          pAdjustMethod = 'fdr',  
                          pvalueCutoff = 0.05,  
                          qvalueCutoff = 1,  
                          readable = FALSE)
  go_results_Up <- res_go_Up@result
  go_results_Down <- res_go_Down@result
  
  go_results_Up<-go_results_Up[c(1,2,5,9)]
  go_results_Down<-go_results_Down[c(1,2,5,9)]
  go_results_Up$cluster<-unique(total$type)[i]
  go_results_Down$cluster<-unique(total$type)[i]
  go_results_Up$type<-"Up"
  go_results_Down$type<-"Down"
  go_all_total<-rbind(go_all_total,go_results_Up,go_results_Down)
}
go_all_total<-as.data.frame(go_all_total)
go_all_total<-filter(go_all_total,pvalue<0.05)
table(go_all_total$cluster)

select_GO<-c("GO:0042113","GO:0042100","GO:0050853","GO:0050851","GO:0002757","GO:0030183","GO:0030595",
             "GO:0045333","GO:0042773","GO:0050821","GO:0006457","GO:0043161","GO:0008380","GO:1903311","GO:0042254","GO:0002181")
select_GO<-as.data.frame(select_GO)
colnames(select_GO)<-"ID"
select_GO<-inner_join(select_GO,go_all_total,by="ID")
select_GO$LogP<- -log10(select_GO$pvalue)

select_GO_Up<-filter(select_GO,type=="Up")
select_GO_Down<-filter(select_GO,type=="Down")
select_GO_Down$LogP<- -select_GO_Down$LogP

select_GO<-rbind(select_GO_Up,select_GO_Down)
select_GO$cluster_type<-paste(select_GO$cluster,select_GO$type,sep="_")
unique(select_GO$cluster_type)
select_GO$cluster_type<-factor(select_GO$cluster_type,
                               levels=c("diff_B_naive_plain_Up","diff_B_inter_plain_Up","diff_B_memory_plain_Up","diff_B_plasma_plain_Up",
                                        "diff_B_naive_plateau_Up","diff_B_inter_plateau_Up","diff_B_memory_plateau_Up","diff_B_plasma_plateau_Up",
                                        "diff_B_naive_plain_Down","diff_B_inter_plain_Down","diff_B_memory_plain_Down","diff_B_plasma_plain_Down",
                                        "diff_B_naive_plateau_Down","diff_B_inter_plateau_Down","diff_B_memory_plateau_Down","diff_B_plasma_plateau_Down"))
unique(select_GO$Description)
select_GO$Description<-factor(select_GO$Description,
                              levels=rev(unique(select_GO$Description)))

bk <- c(seq(-40,-0.1,by=0.1),seq(0,10,by=0.1))
bk

Up<-max(select_GO$LogP)/(max(select_GO$LogP)-min(select_GO$LogP))
Down<- -min(select_GO$LogP)/(max(select_GO$LogP)-min(select_GO$LogP))

ggplot(select_GO,aes(x=cluster_type,y=Description,size=Count,color=LogP))+
  geom_point()+
  scale_color_gradientn( colours= c(colorRampPalette(colors = c("#4C8EC9","#4C8EC9","#4C8EC9","#4C8EC9","white"))(length(bk)*Down),
                                    colorRampPalette(colors = c("white","#DE6653","#DE6653","#DE6653","#DE6653","#DE6653","#DE6653","#DE6653"))(length(bk)*Up)))+
  theme_bw()+
  geom_vline(xintercept = c(4.5,8.5,12.5),linetype="dashed")+
  geom_hline(yintercept = c(9.5),linetype="dashed")+
  labs(x="",y="")+  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  scale_size (range=c (1,6)) +
  theme(panel.border = element_blank())+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  theme(
    axis.text = element_text(color = "black",size=10),               # all tick labels black
    axis.title = element_text(size = 13, color = "black"),   # axis titles size 13 black
    axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1,size=10), 
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )+
  scale_x_discrete(
    labels = function(x) {
      x %>%
        sub("^diff_", "", .) %>%                             # 去掉开头 diff_
        gsub("_(plain|plateau)_(Up|Down)$", "", .)           # 去掉末尾 _plain_Up、_plateau_Down 等
    }
  ) 

ggplot(select_GO,aes(x=cluster_type,y=Description,size=Count,color=LogP))+
  geom_point()+
  scale_color_gradientn( colours= c(colorRampPalette(colors = c("#4EA06B","#4EA06B","#4EA06B","#4EA06B","white"))(length(bk)*Down),
                                    colorRampPalette(colors = c("white","#DDAE57","#DDAE57","#DDAE57","#DDAE57","#DDAE57","#DDAE57","#DDAE57"))(length(bk)*Up)))+
  theme_bw()+
  geom_vline(xintercept = c(4.5,8.5,12.5),linetype="dashed")+
  geom_hline(yintercept = c(9.5),linetype="dashed")+
  labs(x="",y="")+  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  scale_size (range=c (1,6)) +
  theme(panel.border = element_blank())+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  theme(
    axis.text = element_text(color = "black",size=10),               # all tick labels black
    axis.title = element_text(size = 13, color = "black"),   # axis titles size 13 black
    axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1,size=10), 
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )+
  scale_x_discrete(
    labels = function(x) {
      x %>%
        sub("^diff_", "", .) %>%                             # 去掉开头 diff_
        gsub("_(plain|plateau)_(Up|Down)$", "", .)           # 去掉末尾 _plain_Up、_plateau_Down 等
    }
  ) 