library(Seurat)
seurat_integrated1<-readRDS("Seurat.rds")
metadata<-seurat_integrated1@meta.data

# step1:计数(堆积柱形图) ----------------------------------------------------------------
metadata<-seurat_integrated1@meta.data
table(metadata$predicted.celltype.l1)

##统计两种环境下的G0-3的组成
metadata<-seurat_integrated1@meta.data
metadata<-metadata[c("predicted.celltype.l1","origin")]


# 计算每个 origin 分组下的 subtype 组成百分比
percent_data <- metadata %>%
  group_by(origin, predicted.celltype.l1) %>%
  summarise(count = n()) %>%
  mutate(percentage = count / sum(count) * 100)

percent_data$origin<-str_replace_all(percent_data$origin,"plain_before","PB")
percent_data$origin<-str_replace_all(percent_data$origin,"plateau_before","HB")
percent_data$origin<-str_replace_all(percent_data$origin,"plain_after","PA")
percent_data$origin<-str_replace_all(percent_data$origin,"plateau_after","HA")
percent_data$origin=factor(percent_data$origin,
                           levels=c("PB","PA","HB","HA"))

# 使用 ggplot2 绘制柱形图
ggplot(percent_data, aes(x = origin, y = percentage, fill = predicted.celltype.l1)) +
  geom_bar(stat = "identity", position = "stack",color="black",width=0.75) +
  labs(title = "",
       x = "",
       y = "Percentage",
       fill = "Subtype") +
  scale_fill_manual(values = c(
    "B" = "#0073c3",  # 红色
    "CD4 T" = "#efc000",           # 橙色
    "CD8 T" = "#868686",           # 绿色
    "DC" = "#ce534b",# 浅蓝色
    "Mono" = "#7aa6dc",# 紫色
    "Neutrophils" = "#003c68",# 红色
    "NK" = "#907700",   # 青色
    "Platelet" = "#63bc6a"            # 红色
  ))+
  theme_classic()+theme(axis.text.x = element_text(size=10,color="black"),
                        axis.text.y = element_text(size=10,color="black"))


# step2：计数（小提琴图） ----------------------------------------------------------
metadata<-seurat_integrated1@meta.data

library(dplyr)
number<-NA
for(i in 1:4){
  a<-filter(metadata,people==i)
  b1<-cbind(nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="B"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="CD4 T"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="CD8 T"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="DC"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="Mono"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="Neutrophils"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="NK"))/nrow(filter(a,origin=="plain_before")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="Platelet"))/nrow(filter(a,origin=="plain_before")))
  b1
  b2<-cbind(nrow(filter(a,origin=="plain_after" & predicted.celltype.l1=="B"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & predicted.celltype.l1=="CD4 T"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & predicted.celltype.l1=="CD8 T"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & predicted.celltype.l1=="DC"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & predicted.celltype.l1=="Mono"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & predicted.celltype.l1=="Neutrophils"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_after" & predicted.celltype.l1=="NK"))/nrow(filter(a,origin=="plain_after")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="Platelet"))/nrow(filter(a,origin=="plain_before")))
  b2
  b3<-cbind(nrow(filter(a,origin=="plateau_before" & predicted.celltype.l1=="B"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & predicted.celltype.l1=="CD4 T"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & predicted.celltype.l1=="CD8 T"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & predicted.celltype.l1=="DC"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & predicted.celltype.l1=="Mono"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & predicted.celltype.l1=="Neutrophils"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plateau_before" & predicted.celltype.l1=="NK"))/nrow(filter(a,origin=="plateau_before")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="Platelet"))/nrow(filter(a,origin=="plain_before")))
  b3
  b4<-cbind(nrow(filter(a,origin=="plateau_after" & predicted.celltype.l1=="B"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & predicted.celltype.l1=="CD4 T"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & predicted.celltype.l1=="CD8 T"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & predicted.celltype.l1=="DC"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & predicted.celltype.l1=="Mono"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & predicted.celltype.l1=="Neutrophils"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plateau_after" & predicted.celltype.l1=="NK"))/nrow(filter(a,origin=="plateau_after")),
            nrow(filter(a,origin=="plain_before" & predicted.celltype.l1=="Platelet"))/nrow(filter(a,origin=="plain_before")))
  b<-rbind(b1,b2,b3,b4)
  b<-as.data.frame(b)
  
  colnames(b)<-c("B","CD4 T","CD8 T","DC","Mono","Neutrophils","NK","Platelet")
  b$type<-c("plain_before","plain_after","plateau_before","plateau_after")
  b$people<-unique(metadata$people)[i]
  #b<-filter(b,cellnumber>0)
  number<-rbind(number,b)
}

number<-na.omit(number)
number$CD4_CD8=number$`CD4 T`/number$`CD8 T`
number$Neu_Lym=number$Neutrophils/(number$B+number$`CD4 T`+number$`CD8 T`)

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

head(number_m)
number_m$variable

# step3：多组火山图 ----------------------------------------------------------

table(seurat_integrated@meta.data$predicted.celltype.l1)

Idents(seurat_integrated)="predicted.celltype.l1"

B.single <- subset(seurat_integrated, predicted.celltype.l1=="B")
CD4T.single <- subset(seurat_integrated, predicted.celltype.l1=="CD4 T")
CD8T.single <- subset(seurat_integrated, predicted.celltype.l1=="CD8 T")
DC.single <- subset(seurat_integrated, predicted.celltype.l1=="DC")
Mono.single <- subset(seurat_integrated, predicted.celltype.l1=="Mono")
Neutrophils.single <- subset(seurat_integrated, predicted.celltype.l1=="Neutrophils")
NK.single <- subset(seurat_integrated, predicted.celltype.l1=="NK")
Platelet.single <- subset(seurat_integrated, predicted.celltype.l1=="Platelet")

nrow(B.single@meta.data)
nrow(CD4T.single@meta.data)
nrow(CD8T.single@meta.data)
nrow(DC.single@meta.data)
nrow(Mono.single@meta.data)
nrow(Neutrophils.single@meta.data)
nrow(NK.single@meta.data)
nrow(Platelet.single@meta.data)

DefaultAssay(B.single) <- "RNA"
DefaultAssay(CD4T.single) <- "RNA"
DefaultAssay(CD8T.single) <- "RNA"
DefaultAssay(DC.single) <- "RNA"
DefaultAssay(Mono.single) <- "RNA"
DefaultAssay(Neutrophils.single) <- "RNA"
DefaultAssay(NK.single) <- "RNA"
DefaultAssay(Platelet.single) <- "RNA"

B.single <- JoinLayers(B.single) #seurat v5需要先跑joinlayer，结构有改变。
CD4T.single <- JoinLayers(CD4T.single) #seurat v5需要先跑joinlayer，结构有改变。
CD8T.single <- JoinLayers(CD8T.single) #seurat v5需要先跑joinlayer，结构有改变。
DC.single <- JoinLayers(DC.single) #seurat v5需要先跑joinlayer，结构有改变。
Mono.single <- JoinLayers(Mono.single) #seurat v5需要先跑joinlayer，结构有改变。
Neutrophils.single <- JoinLayers(Neutrophils.single) #seurat v5需要先跑joinlayer，结构有改变。
NK.single <- JoinLayers(NK.single) #seurat v5需要先跑joinlayer，结构有改变。
Platelet.single <- JoinLayers(Platelet.single) #seurat v5需要先跑joinlayer，结构有改变。

diff_B_plain <- FindMarkers(B.single, min.pct = 0.1, 
                            logfc.threshold = 0.1,
                            group.by = "origin",
                            ident.1 ="plain_after",
                            ident.2="plain_before")
diff_B_plain$type<-"diff_B_plain"
diff_B_plain$Symbol<-rownames(diff_B_plain)

diff_B_plateau <- FindMarkers(B.single, min.pct = 0.1, 
                              logfc.threshold = 0.1,
                              group.by = "origin",
                              ident.1 ="plateau_after",
                              ident.2="plateau_before")
diff_B_plateau$type<-"diff_B_plateau"
diff_B_plateau$Symbol<-rownames(diff_B_plateau)

diff_CD4T_plain <- FindMarkers(CD4T.single, min.pct = 0.1, 
                               logfc.threshold = 0.1,
                               group.by = "origin",
                               ident.1 ="plain_after",
                               ident.2="plain_before")
diff_CD4T_plain$type<-"diff_CD4T_plain"
diff_CD4T_plain$Symbol<-rownames(diff_CD4T_plain)

diff_CD4T_plateau <- FindMarkers(CD4T.single, min.pct = 0.1, 
                                 logfc.threshold = 0.1,
                                 group.by = "origin",
                                 ident.1 ="plateau_after",
                                 ident.2="plateau_before")
diff_CD4T_plateau$type<-"diff_CD4T_plateau"
diff_CD4T_plateau$Symbol<-rownames(diff_CD4T_plateau)

diff_CD8T_plain <- FindMarkers(CD8T.single, min.pct = 0.1, 
                               logfc.threshold = 0.1,
                               group.by = "origin",
                               ident.1 ="plain_after",
                               ident.2="plain_before")
diff_CD8T_plain$type<-"diff_CD8T_plain"
diff_CD8T_plain$Symbol<-rownames(diff_CD8T_plain)

diff_CD8T_plateau <- FindMarkers(CD8T.single, min.pct = 0.1, 
                                 logfc.threshold = 0.1,
                                 group.by = "origin",
                                 ident.1 ="plateau_after",
                                 ident.2="plateau_before")
diff_CD8T_plateau$type<-"diff_CD8T_plateau"
diff_CD8T_plateau$Symbol<-rownames(diff_CD8T_plateau)

diff_DC_plain <- FindMarkers(DC.single, min.pct = 0.1, 
                             logfc.threshold = 0.1,
                             group.by = "origin",
                             ident.1 ="plain_after",
                             ident.2="plain_before")
diff_DC_plain$type<-"diff_DC_plain"
diff_DC_plain$Symbol<-rownames(diff_DC_plain)


diff_DC_plateau <- FindMarkers(DC.single, min.pct = 0.1, 
                               logfc.threshold = 0.1,
                               group.by = "origin",
                               ident.1 ="plateau_after",
                               ident.2="plateau_before")
diff_DC_plateau$type<-"diff_DC_plateau"
diff_DC_plateau$Symbol<-rownames(diff_DC_plateau)

diff_Mono_plain <- FindMarkers(Mono.single, min.pct = 0.1, 
                               logfc.threshold = 0.1,
                               group.by = "origin",
                               ident.1 ="plain_after",
                               ident.2="plain_before")
diff_Mono_plain$type<-"diff_Mono_plain"
diff_Mono_plain$Symbol<-rownames(diff_Mono_plain)

diff_Mono_plateau <- FindMarkers(Mono.single, min.pct = 0.1, 
                                 logfc.threshold = 0.1,
                                 group.by = "origin",
                                 ident.1 ="plateau_after",
                                 ident.2="plateau_before")
diff_Mono_plateau$type<-"diff_Mono_plateau"
diff_Mono_plateau$Symbol<-rownames(diff_Mono_plateau)

diff_Neutrophils_plain <- FindMarkers(Neutrophils.single, min.pct = 0.1, 
                                      logfc.threshold = 0.1,
                                      group.by = "origin",
                                      ident.1 ="plain_after",
                                      ident.2="plain_before")
diff_Neutrophils_plain$type<-"diff_Neutrophils_plain"
diff_Neutrophils_plain$Symbol<-rownames(diff_Neutrophils_plain)

diff_Neutrophils_plateau <- FindMarkers(Neutrophils.single, min.pct = 0.1, 
                                        logfc.threshold = 0.1,
                                        group.by = "origin",
                                        ident.1 ="plateau_after",
                                        ident.2="plateau_before")
diff_Neutrophils_plateau$type<-"diff_Neutrophils_plateau"
diff_Neutrophils_plateau$Symbol<-rownames(diff_Neutrophils_plateau)

diff_NK_plain <- FindMarkers(NK.single, min.pct = 0.1, 
                             logfc.threshold = 0.1,
                             group.by = "origin",
                             ident.1 ="plain_after",
                             ident.2="plain_before")
diff_NK_plain$type<-"diff_NK_plain"
diff_NK_plain$Symbol<-rownames(diff_NK_plain)

diff_NK_plateau <- FindMarkers(NK.single, min.pct = 0.1, 
                               logfc.threshold = 0.1,
                               group.by = "origin",
                               ident.1 ="plateau_after",
                               ident.2="plateau_before")
diff_NK_plateau$type<-"diff_NK_plateau"
diff_NK_plateau$Symbol<-rownames(diff_NK_plateau)

diff_Platelet_plain <- FindMarkers(Platelet.single, min.pct = 0.1, 
                                   logfc.threshold = 0.1,
                                   group.by = "origin",
                                   ident.1 ="plain_after",
                                   ident.2="plain_before")
diff_Platelet_plain$type<-"diff_Platelet_plain"
diff_Platelet_plain$Symbol<-rownames(diff_Platelet_plain)

diff_Platelet_plateau <- FindMarkers(Platelet.single, min.pct = 0.1, 
                                     logfc.threshold = 0.1,
                                     group.by = "origin",
                                     ident.1 ="plateau_after",
                                     ident.2="plateau_before")
diff_Platelet_plateau$type<-"diff_Platelet_plateau"
diff_Platelet_plateau$Symbol<-rownames(diff_Platelet_plateau)


total<-rbind(diff_B_plain,diff_B_plateau,
             diff_CD4T_plain,diff_CD4T_plateau,
             diff_CD8T_plain,diff_CD8T_plateau,
             diff_DC_plain,diff_DC_plateau,
             diff_Mono_plain,diff_Mono_plateau,
             diff_Neutrophils_plain,diff_Neutrophils_plateau,
             diff_NK_plain,diff_NK_plateau,
             diff_Platelet_plain,diff_Platelet_plateau)


library(readxl)

total_Up<-filter(total,avg_log2FC>0,p_val<0.05)
total_Down<-filter(total,avg_log2FC<0,p_val<0.05)
total_Nonsig<-filter(total,p_val>0.05)
total_Up$Type<-"Up"
total_Down$Type<-"Down"
total_Nonsig$Type<-"Nonsig"
total<-rbind(total_Up,total_Down,total_Nonsig)
total$origin<-word(total$type,3,sep=fixed("_"))
library(readxl)
library(dplyr)

library(ggplot2)
dfcol<-data.frame(x=c(1:16),
                  y=0,
                  label=unique(total$type))

#plain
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

mycol <- rev(c("#0073c3","#efc000", "#868686", "#ce534b","#7aa6dc","#003c68","#907700","#63bc6a"))

dfcol<-data.frame(x=c(1:8),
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

Num$Var1=rep(c("Platelet","NK","Neutrophils","Mono","DC","CD8T","CD4T","B"),2)
Num$Var1<-factor(Num$Var1,levels=c("Platelet","NK","Neutrophils","Mono","DC","CD8T","CD4T","B"))

Num$Type=factor(Num$Type,levels=c("Up","Down"))

p2=ggplot(Num, aes(x = Freq, y = Var1, fill = Type)) +
  geom_bar(stat = "identity", position = "identity", aes(x = ifelse(Type == "Up", Freq, -Freq)),color="black") +
  labs(x = "Number of Differential genes", y = "", title = "") +
  theme_classic()+
  geom_vline(xintercept = 0,linetype="dashed")+
  scale_fill_manual(values = c("#DE6653","#4C8EC9"))+
  theme(axis.text.x = element_text(size=10,color="black"),
        axis.title.x = element_text(size=12,color="black"),
        axis.text.y = element_text(size=10,color="black"))+
  theme(axis.text.x = element_text(size = 10, color = "black"),
        #axis.text.y = element_blank(),  # 隐藏 Y 轴标签
        axis.ticks.y = element_blank(),  # 隐藏 Y 轴刻度
        axis.line.y = element_blank())

p1|p2

#plateau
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

mycol <- rev(c("#0073c3","#efc000", "#868686", "#ce534b","#7aa6dc","#003c68","#907700","#63bc6a"))

dfcol<-data.frame(x=c(1:8),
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

Num2$Var1=rep(c("Platelet","NK","Neutrophils","Mono","DC","CD8T","CD4T","B"),2)
Num2$Var1<-factor(Num2$Var1,levels=c("Platelet","NK","Neutrophils","Mono","DC","CD8T","CD4T","B"))
Num2$Var1
Num2$Type=factor(Num2$Type,levels=c("Up","Down"))

p4=ggplot(Num2, aes(x = Freq, y = Var1, fill = Type)) +
  geom_bar(stat = "identity", position = "identity", aes(x = ifelse(Type == "Up", Freq, -Freq)),color="black") +
  labs(x = "Number of Differential genes", y = "", title = "") +
  theme_classic()+
  geom_vline(xintercept = 0,linetype="dashed")+
  scale_fill_manual(values = c("#DDAE57","#4EA06B"))+
  theme(axis.text.x = element_text(size=10,color="black"),
        axis.title.x = element_text(size=12,color="black"),
        axis.text.y = element_text(size=10,color="black"))+
  theme(axis.text.x = element_text(size = 10, color = "black"),
        #axis.text.y = element_blank(),  # 隐藏 Y 轴标签
        axis.ticks.y = element_blank(),  # 隐藏 Y 轴刻度
        axis.line.y = element_blank())

p4
p3|p4
(p1|p2)/(p3|p4)

#4种DEGs的比较
Num$type="Plain"
Num2$type="Plateau"
total_num=rbind(Num,Num2)
total_num$type1=paste(total_num$type,total_num$Type,sep="_")

print(total_num)

library(ggplot2)
library(dplyr)
library(tidyr)
library(forcats)

# 准备数据
plot_data <- total_num %>%
  mutate(Var1 = as.factor(Var1)) %>%
  # 确保因子顺序正确
  mutate(type1 = factor(type1, levels = c("Plain_Up", "Plain_Down", "Plateau_Up", "Plateau_Down")),
         Var1 = fct_rev(Var1)) # 反转因子使图表从上到下显示

# 定义颜色
fill_colors <- c("Plain_Up" = "#DE6653", 
                 "Plain_Down" = "#4C8EC9", 
                 "Plateau_Up" = "#DDAE57", 
                 "Plateau_Down" = "#4EA06B")

# 绘制横向堆叠柱形图
# 绘制百分比堆叠横向柱形图
ggplot(plot_data, aes(x = Freq, y = Var1, fill = type1)) +
  geom_col(position = "fill", width = 0.75,color="black") +  # position = "fill" 使柱子标准化为100%
  scale_fill_manual(
    values = fill_colors,
    name = "Expression Type",
    labels = c("Plain Up", "Plain Down", "Plateau Up", "Plateau Down")
  ) +
  scale_x_continuous(
    labels = scales::percent,  # 横坐标显示百分比
  ) +
  labs(
    x = "Percentage of Genes",
    y = "",
    title = ""
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  ) +coord_flip()+
  theme(axis.text.x = element_text(size=10,color="black", angle = 45, hjust = 1),
        axis.text.y = element_text(size=10,color="black"),
        axis.title = element_text(size=13,color="black"))


# step5：富集分析 --------------------------------------------------------------------

total<-rbind(diff_B_plain,diff_B_plateau,
             diff_CD4T_plain,diff_CD4T_plateau,
             diff_CD8T_plain,diff_CD8T_plateau,
             diff_DC_plain,diff_DC_plateau,
             diff_Mono_plain,diff_Mono_plateau,
             diff_Neutrophils_plain,diff_Neutrophils_plateau,
             diff_NK_plain,diff_NK_plateau,
             diff_Platelet_plain,diff_Platelet_plateau)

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
for(i in 1:16){
  a<-filter(total,type==unique(total$type)[i])
  a_Up<-filter(a,avg_log2FC>0)
  a_Down<-filter(a,avg_log2FC<0)
  
  geneDEG_Up <- a_Up$Symbol
  geneDEG_Down <- a_Down$Symbol
  
  res_go_Up <- enrichGO(gene = geneDEG_Up,  #待富集的基因列表
                        OrgDb = org.Hs.eg.db,  #指定物种的基因数据库，示例物种是绵羊（sheep）
                        keyType = 'SYMBOL',  #指定给定的基因名称类型，例如这里以 entrze id 为例
                        ont = 'BP',  #GO Ontology，可选 BP、MF、CC，也可以指定 ALL 同时计算 3 者
                        pAdjustMethod = 'fdr',  #指定 p 值校正方法
                        pvalueCutoff = 0.05,  #指定 p 值阈值（可指定 1 以输出全部）
                        qvalueCutoff = 1,  #指定 q 值阈值（可指定 1 以输出全部）
                        readable = FALSE)
  
  res_go_Down <- enrichGO(gene = geneDEG_Down,  #待富集的基因列表
                          OrgDb = org.Hs.eg.db,  #指定物种的基因数据库，示例物种是绵羊（sheep）
                          keyType = 'SYMBOL',  #指定给定的基因名称类型，例如这里以 entrze id 为例
                          ont = 'BP',  #GO Ontology，可选 BP、MF、CC，也可以指定 ALL 同时计算 3 者
                          pAdjustMethod = 'fdr',  #指定 p 值校正方法
                          pvalueCutoff = 0.05,  #指定 p 值阈值（可指定 1 以输出全部）
                          qvalueCutoff = 1,  #指定 q 值阈值（可指定 1 以输出全部）
                          readable = FALSE)
  go_results_Up <- res_go_Up@result
  go_results_Down <- res_go_Down@result
  
  go_results_Up$cluster<-unique(total$type)[i]
  go_results_Down$cluster<-unique(total$type)[i]
  go_results_Up$type<-"Up"
  go_results_Down$type<-"Down"
  go_all_total<-rbind(go_all_total,go_results_Up,go_results_Down)
  print(unique(total$type)[i])
}

go_all_total<-as.data.frame(go_all_total)
go_all_total<-filter(go_all_total,pvalue<0.05)
table(go_all_total$cluster)
write.xlsx(go_all_total,"All_cluster_GO_term1.xlsx")

# step6:富集分析可视化 ---------------------------------------------------------------
go_all_total=read_excel("All_cluster_GO_term1.xlsx")

select_GO<-c(
  "oxidative phosphorylation","aerobic respiration",
  "RNA splicing","mRNA splicing, via spliceosome",
  "translational initiation","ribosome biogenesis","rRNA metabolic process",
  "response to endoplasmic reticulum stress","response to unfolded protein","protein folding","proteasome-mediated ubiquitin-dependent protein catabolic process","regulation of intracellular protein transport",
  "Golgi vesicle transport","endosomal transport",
  "telomere maintenance via telomerase","RNA-templated DNA biosynthetic process",
  "epigenetic regulation of gene expression","histone modification",
  "response to virus","viral process",
  "regulation of innate immune response","immune response-activating signaling pathway","pattern recognition receptor signaling pathway",
  "positive regulation of cytokine production","type II interferon production","response to interferon-beta","type I interferon production",
  "regulation of adaptive immune response","B cell activation","regulation of T cell activation","leukocyte mediated cytotoxicity","regulation of cell killing",
  "granulocyte chemotaxis","leukocyte chemotaxis",
  "regulation of hemopoiesis","platelet activation","blood coagulation")

select_GO<-c(
  "oxidative phosphorylation","aerobic respiration",
  "regulation of mRNA metabolic process","rRNA metabolic process",
  "ribosome biogenesis","translational initiation","response to unfolded protein","protein folding","proteasome-mediated ubiquitin-dependent protein catabolic process","regulation of intracellular protein transport",
  "Golgi vesicle transport","endosomal transport",
  "telomere maintenance via telomerase","RNA-templated DNA biosynthetic process",
  "epigenetic regulation of gene expression",
  
  "B cell activation","CD4-positive, alpha-beta T cell activation","CD8-positive, alpha-beta T cell activation","neutrophil activation","neutrophil degranulation","natural killer cell activation",
  "leukocyte mediated cytotoxicity","reactive oxygen species biosynthetic process",
  "chemotaxis","phagocytosis",
  "immune response-activating signaling pathway","pattern recognition receptor signaling pathway","small GTPase mediated signal transduction",
  "positive regulation of cytokine production","type II interferon production","type I interferon production",
  "regulation of hemopoiesis","platelet activation","blood coagulation")

select_GO<-as.data.frame(select_GO)
colnames(select_GO)<-"Description"
select_GO<-inner_join(select_GO,go_all_total,by="Description")
select_GO$LogP<- -log10(select_GO$pvalue)

select_GO_Up<-filter(select_GO,type=="Up")
select_GO_Down<-filter(select_GO,type=="Down")
select_GO_Down$LogP<- -select_GO_Down$LogP

select_GO<-rbind(select_GO_Up,select_GO_Down)
select_GO$cluster_type<-paste(select_GO$cluster,select_GO$type,sep="_")
unique(select_GO$cluster_type)
select_GO$cluster_type <- factor(
  select_GO$cluster_type,
  levels = c(
    # plain Up
    "diff_B_plain_Up","diff_CD4T_plain_Up","diff_CD8T_plain_Up","diff_DC_plain_Up","diff_Mono_plain_Up","diff_Neutrophils_plain_Up","diff_NK_plain_Up","diff_Platelet_plain_Up",
    # plateau Up
    "diff_B_plateau_Up","diff_CD4T_plateau_Up","diff_CD8T_plateau_Up","diff_DC_plateau_Up","diff_Mono_plateau_Up","diff_Neutrophils_plateau_Up","diff_NK_plateau_Up","diff_Platelet_plateau_Up",
    # plain Down
    "diff_B_plain_Down","diff_CD4T_plain_Down","diff_CD8T_plain_Down","diff_DC_plain_Down","diff_Mono_plain_Down","diff_Neutrophils_plain_Down","diff_NK_plain_Down","diff_Platelet_plain_Down",
    # plateau Down
    "diff_B_plateau_Down","diff_CD4T_plateau_Down","diff_CD8T_plateau_Down","diff_DC_plateau_Down","diff_Mono_plateau_Down","diff_Neutrophils_plateau_Down","diff_NK_plateau_Down","diff_Platelet_plateau_Down"
  )
)

unique(select_GO$Description)
select_GO$Description<-factor(select_GO$Description,
                              levels=rev(unique(select_GO$Description)))

bk <- c(seq(-40,-0.1,by=0.1),seq(0,10,by=0.1))
bk

Up<-max(select_GO$LogP)/(max(select_GO$LogP)-min(select_GO$LogP))
Down<- -min(select_GO$LogP)/(max(select_GO$LogP)-min(select_GO$LogP))

ggplot(select_GO,aes(x=cluster_type,y=Description,size=Count,color=LogP))+
  geom_point()+
  scale_color_gradientn( colours= c(colorRampPalette(colors = c("#3372BD","#3372BD","#3372BD","#3372BD","#3372BD","#3372BD","#3372BD","white"))(length(bk)*Down),
                                    colorRampPalette(colors = c("white","#D53A33","#D53A33","#D53A33"))(length(bk)*Up)))+
  theme_bw()+
  geom_vline(xintercept = c(8.5,16.5,24.5),linetype="dashed")+
  geom_hline(yintercept = c(19.5),linetype="dashed")+
  labs(x="",y="")+  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  scale_size (range=c (1,6)) +
  theme(panel.border = element_blank())+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  theme(
    axis.text = element_text(color = "black",size=10),               # all tick labels black
    axis.title = element_text(size = 13, color = "black"),   # axis titles size 13 black
    axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1,size=9), 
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
  scale_color_gradientn( colours= c(colorRampPalette(colors = c("#4C8EC9","#4C8EC9","#4C8EC9","#4C8EC9","#4C8EC9","#4C8EC9","#4C8EC9","white"))(length(bk)*Down),
                                    colorRampPalette(colors = c("white","#DE6653","#DE6653","#DE6653"))(length(bk)*Up)))+
  theme_bw()+
  geom_vline(xintercept = c(8.5,16.5,24.5),linetype="dashed")+
  geom_hline(yintercept = c(19.5),linetype="dashed")+
  labs(x="",y="")+  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  scale_size (range=c (1,6)) +
  theme(panel.border = element_blank())+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  theme(
    axis.text = element_text(color = "black",size=10),               # all tick labels black
    axis.title = element_text(size = 13, color = "black"),   # axis titles size 13 black
    axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1,size=9), 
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
  scale_color_gradientn( colours= c(colorRampPalette(colors = c("#4EA06B","#4EA06B","#4EA06B","#4EA06B","#4EA06B","#4EA06B","#4EA06B","white"))(length(bk)*Down),
                                    colorRampPalette(colors = c("white","#DDAE57","#DDAE57","#DDAE57"))(length(bk)*Up)))+
  theme_bw()+
  geom_vline(xintercept = c(8.5,16.5,24.5),linetype="dashed")+
  geom_hline(yintercept = c(19.5),linetype="dashed")+
  labs(x="",y="")+  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))+
  scale_size (range=c (1,6)) +
  theme(panel.border = element_blank())+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  theme(
    axis.text = element_text(color = "black",size=10),               # all tick labels black
    axis.title = element_text(size = 13, color = "black"),   # axis titles size 13 black
    axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1,size=9), 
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
