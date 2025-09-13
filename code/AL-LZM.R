#0.加载包----
library(Seurat)
library(harmony)
library(tidyverse)
library(dplyr)
library(patchwork)
library(tidydr)
library(ggplot2)
library(cowplot)
library(magrittr)
library(CellChat)
library(tidydr)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
setwd("D:/lv/Article-AL")
setwd("D:/lv/Article-AL/Cellchat_FAP-Mar")
getwd()
load("D:/lv/Article-AL/scRNA_harmony新注释.Rdata")
load("D:/lv/Article-AL/scRNA_harmony新注释.Rdata")
# setwd("D:/lv/Article-AL/count")
# ATNTCHOB <- GetAssayData(scRNA_harmony, layer = "counts")
# write.csv(ATNTCHOB,"ATNTCHOB.csv",row.names = T)
# write.csv(t(as.matrix(GetAssayData(scRNA_harmony, slot = "counts"))),file = "ATNTCHOB.csv")

write.csv(t(as.matrix(GetAssayData(scRNA_harmony, slot = "counts"))),file = "ATNTCHOB.csv")
write.csv(t(as.matrix(GetAssayData(Fib, layer = "counts"))),file = "ATNTCHOB.csv")
write.csv(t(as.matrix(GetAssayData(Mac, layer = "counts"))),file = "ATNTCHOB.csv")


#1.数据导入与预处理----
####1.1、批量读取单细胞数据数据####
# 使用list.files函数列出给定目录下所有的文件和文件夹名
dir_name <- list.files('data/') 
dir_name
# 初始化一个空列表来存储Seurat对象
scRNAlist <- list()
# 开始遍历目录名列表
for(i in 1:length(dir_name)){
  counts <- Read10X(data.dir = 
                      paste("D:/lv/Article-AL/data/", dir_name[i], sep = ""))
  # 使用CreateSeuratObject函数创建Seurat对象，使用counts矩阵，设置项目名为目录名
  # min.cells参数设置最小细胞数目为3，min.features设置最小基因数目为300
  scRNAlist[[i]] <- CreateSeuratObject(counts, project = dir_name[i],min.cells = 3, min.features = 300)
}

scRNAlist#查看样本信息


####1.2、批量计算每个样本的线粒体和红细胞比例####
#注意如果为小鼠"^MT-"得改成小写""^mt-""
# 再把45-49行替换为：sc[["HB_percent"]] <- PercentageFeatureSet(sc, pattern = "^Hb[^(p)]")
for(i in 1:length(scRNAlist)){
  sc <- scRNAlist[[i]]#获取scRNAlist中的第i个Seurat对象
  # 计算线粒体比例
  sc[["mt_percent"]] <- PercentageFeatureSet(sc, pattern = "^MT-")#计算以"MT-"开头的基因比例
  # 计算红细胞比例
  HB_genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ") #定义红细胞基因列表
  HB_m <- match(HB_genes, rownames(sc@assays$RNA))#在Seurat对象的RNA数据中查找红细胞基因的索引位置
  HB_genes <- rownames(sc@assays$RNA)[HB_m]  # 获取匹配到的红细胞基因的行名
  HB_genes <- HB_genes[!is.na(HB_genes)]  # 删除NA值（未匹配到的基因）
  sc[["HB_percent"]] <- PercentageFeatureSet(sc, features=HB_genes)   #计算红细胞基因比例，将结果存储在名为"HB_percent"的新列中
  # 将sc赋值给scRNAlist[[i]]
  scRNAlist[[i]] <- sc
  # 删除sc
  rm(sc)
}


####1.3、批量绘制质控前小提琴图####
violin_before <- list()
for(i in 1:length(scRNAlist)){
  violin_before[[i]] <- VlnPlot(scRNAlist[[i]],
                                slot = "counts",#V5版本用layer
                                features = c("nFeature_RNA", "nCount_RNA", "mt_percent","HB_percent"), 
                                pt.size = 0.01, 
                                ncol = 4) 
}
violin_before## 输出质控前的小提琴图，有多少样本就会输出多少张图片
violin_before[[1]]#改数字查看某一样本的数据情况



####1.4、批量过滤细胞、MT、HB基因####
scRNAlist <- lapply(X = scRNAlist, FUN = function(x){
  x <- subset(x, #怀疑有双细胞的nFeature_RNA可以设置第一点，最低5K吧
              subset = nFeature_RNA > 300 & nFeature_RNA < 7000 & 
                mt_percent < 10 & 
                HB_percent < 3 & 
                nCount_RNA < quantile(nCount_RNA,0.97) & 
                nCount_RNA > 1000)})
# 一般默认线粒体含量至少要小于20%，红细胞的数目要至少小于5%；
# 在这里我们将过滤严格一点，调整为：
# nFeature_RNA：每个细胞检测表达的基因数目大于300，小于7000；
# nCount_RNA:每个细胞测序的UMI count含量大于1000，且剔除最大的前3%的细胞；
# mt_percent:每个细胞的线粒体基因表达量占总体基因的比例小于10%；
# HB_percent：每个细胞红细胞基因表达量占总体基因的比例小于3%。

# ps:没有固定的阈值标准，要根据自己的数据调整参数不断尝试，才能找到最佳结果。
View(scRNAlist[[1]]@meta.data)




####1.5、merge合并样本####
scRNAlist_merge <- merge(x=scRNAlist[[1]],y=scRNAlist[-1],add.cell.ids = dir_name)
#质控后的数据（小提琴提）
VlnPlot(scRNAlist_merge,
        features = c("nFeature_RNA", "nCount_RNA", "mt_percent","HB_percent"), 
        split.by = "orig.ident",
        slot = "counts",
        pt.size = 0.01, 
        ncol = 4)
## 统计细胞数
table(scRNAlist_merge[[]]$orig.ident)

#简单查看下层级结构，SeuratV5比起SeuratV4在RNA下多了个layers。
# 去年就做了视频讲解:https://www.bilibili.com/video/BV1KC4y197gd/?spm_id_from=333.999.0.0
# 并且layers下每个样本counts是分开的
# 主要目的是优化内存
scRNAlist_merge@assays$RNA@layers



####1.6、metadata增加分组####
# （方法很多，也可以不加分组，因为orig.ident就是一个样本分组了）
#这里根据细胞名称分成tumor和normal组
group=str_split(colnames(scRNAlist_merge@assays$RNA),'_',simplify = T)[,1]
group=ifelse(str_detect(group,"no$"),"normal","aspect losing")
table(group)

scRNAlist_merge$group = group
scRNAlist_merge$group[1:5]





####1.7、标准化&高变基因&归一化&PCA####
scRNAlist_merge <- NormalizeData(scRNAlist_merge)
scRNAlist_merge <- FindVariableFeatures(scRNAlist_merge)
scRNAlist_merge <- ScaleData(scRNAlist_merge, vars.to.regress = c("mt_percent"))#消除线粒体影响
scRNAlist_merge <- RunPCA(scRNAlist_merge, verbose=F)


####1.8、选择Harmony整合去批次####
###Integrated with harmony
# scRNA_harmony <- IntegrateLayers(object = scRNAlist_merge, 
#                                  method = HarmonyIntegration, 
#                                  orig.reduction = "pca", 
#                                  new.reduction = "harmony",
#                                  verbose = FALSE)
#V4版本
scRNA_harmony <- RunHarmony(scRNAlist_merge, group.by.vars = "orig.ident")
scRNA_harmony <- RunPCA(scRNAlist_merge, reduction.name = "harmony")

####1.9、JoinLayers合并样本counts和data####
# scRNA_harmony[["RNA"]] <- JoinLayers(scRNA_harmony[["RNA"]])




####1.10、降维聚类Umap图####
#注意reduction 得选择"integrated.Harmony",如果是CCA就得reduction = "integrated.cca"
ElbowPlot(scRNA_harmony, ndims = 50)
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:20)
#这里分辨率resolution选择0.1-1直接，待会根据样本选择一个就行
scRNA_harmony <- FindClusters(scRNA_harmony, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
scRNA_harmony <- RunUMAP(scRNA_harmony, dims = 1:20, reduction = "harmony")
scRNA_harmony <- RunTSNE(scRNA_harmony, dims = 1:20, reduction = "harmony")

#保存降维聚类后的数据
save(scRNA_harmony,file = "scRNA_harmony.RDS")
#加载数据
load("scRNA_harmony.RDS")

#聚类树看下
# install.packages("clustree")
# install.packages("igraph")
library(clustree)
clustree(scRNA_harmony)

#Umap图看下Harmony整合情况
DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")+
  ggtitle("Harmony")

scRNA_harmony$RNA_snn_res.0.2#resolution 0.2分成16个cluster
Idents(scRNA_harmony) <- "RNA_snn_res.0.2"#设置默认分辨率为0.2，这步千万别忘了

DimPlot(scRNA_harmony, reduction = "umap")




####如何提取数据####
#提取counts
#1
scRNA_counts=LayerData(scRNA_harmony, assay="RNA", layer='counts')
scRNA_counts=as.data.frame(scRNA_counts)
#2
scRNA_counts=GetAssayData(scRNA_harmony, assay="RNA", layer='counts')
scRNA_counts=as.data.frame(scRNA_counts)

#提取data
scRNA_data=LayerData(scRNA_harmony, assay="RNA", layer='data')
scRNA_data=as.data.frame(scRNA_counts)
#保存就用write.table()函数

####求每个cluster的平均表达量AverageExpression
av_seurat=AverageExpression(scRNA_harmony,assays = "RNA",group.by = "RNA_snn_res.0.2")
av_seurat=as.data.frame(av_seurat$RNA)
av_seurat


####伪bulk数据AggregateExpression
# Returns summed counts ("pseudobulk") for each identity class.
av_seurat <- AggregateExpression(scRNA_harmony, assay = "RNA",group.by = "RNA_snn_res.0.2")
av_seurat <- AggregateExpression(scRNA_harmony, assay = "RNA",group.by = "group",)
av_seurat <- AggregateExpression(scRNA_harmony, assay = "RNA",group.by = c("group","orig.ident"))

av_seurat=as.data.frame(av_seurat$RNA)
av_seurat

vec <- c("1","2")
vec2 <- c("3","4")
vec<- vec2

####1.11、细胞注释####
# 详细注释教程：https://www.bilibili.com/video/BV16N411g7wA/?spm_id_from=333.788&vd_source=de223d3904503f0afb0ceb831bc2e650
plot1 =DimPlot(scRNA_harmony, reduction = "umap",label = T) 
plot2 = DimPlot(scRNA_harmony, reduction = "umap", group.by='orig.ident')
View(scRNA_harmony@meta.data)
table(scRNA_harmony@meta.data$orig.ident)
# al    no 
# 11246  6600 
markers <- FindAllMarkers(object = scRNA_harmony, test.use="wilcox" ,
                          only.pos = TRUE,
                          logfc.threshold = 0.25,min.pct = 0.25)
all.markers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val_adj<0.05)
#筛选出P<0.05的marker基因
top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
# top15 = all.markers %>% group_by(cluster) %>% top_n(n = 15, wt = avg_log2FC)
View(top10)
write.csv(top10,"12cluster_top10.csv",row.names = T)
# c0(Macrophage):VlnPlot(scRNA_harmony,features = c("CD14","CD68","ITGAM"))
# c1(Fibroblast):VlnPlot(scRNA_harmony,features = c("PDGFRA","COL3A1","FAP"))
# c2(Endothelial cell):VlnPlot(scRNA_harmony,features = c("SELE","VWF"))
# c3(T cell):VlnPlot(scRNA_harmony,features = c("CD3D","CD4","IL2RA"))
# c4(NK cell):VlnPlot(scRNA_harmony,features = c("NCAM1","FCGR3A","NCR1"))
# C5(Smooth muscle cell):VlnPlot(scRNA_harmony,features = c("ACTA2","TAGLN"))
# c6(B cell):VlnPlot(scRNA_harmony,features = c("IGHD","PAX5","FCRL1","CD79A","MS4A1"))
# c7(Vascular endothelial cell):VlnPlot(scRNA_harmony,features = c("VWF","PECAM1"))
# c8(Neutrophil):VlnPlot(scRNA_harmony,features = c("PTPRC","ITGAM","FCGR3A"))
# c9(Macrophage):VlnPlot(scRNA_harmony,features = c("CD14","CD68","ITGAM"))
# c10(osteoclast):VlnPlot(scRNA_harmony,features = c("TNFRSF11A","TNFSF11","ACP5","NFATC1","CTSK","CALCR","ACP5"))
  # c11(Mast cell):VlnPlot(scRNA_harmony,features = c("CST3","KIT"))

VlnPlot(scRNA_harmony,features = c("S100A8","S100A9","S100A12"))
#整理的一些marker
# genes_to_check = c('PTPRC','CD3D','CD3E','CD4','CD8A',## Tcells
#                    'CSPG4',#Pericyte
#                    'ENPP3','FCER1A','FCGR1A','FCGR2A', 'FCGR2B',#Mast cell
#                    'AQP3', 'MUC5AC', 'MUC5B', 'PIGR', 'SCGB1A1',#Airway secretory cell
#                    'THBD', 'CD1C','CLEC4C','CD83','HLA.DQA2','HLA.DQA1',#Dendritic cell
#                    'KRT19','ITGAE', 'VCAM1', 'IL6R', 'ANPEP', 'CD24', 'CDH1',#Epithelial cell
#                    'MUC1','ABCA3', 'LPCAT1', 'NAPSA', 'SFTPB', 'SFTPC', 'SLC34A2',#lung Epithelial cell
#                    'ACTA2', 'PDGFRA', 'PDGFRB','THY1',#Fibroblast
#                    'CD19', 'CD79A', 'MS4A1', # B cells
#                    'TAGLN2','CD5',#Activated B cell
#                    'CD27', 'CD38','LY9', 'LAIR1', 'ICAM1','KIT',  # plasma 
#                    'NKG7','GNLY',#NK
#                    'CD8B', 'ZNF683','FCGR3A', 'FCGR3B', 'NCAM1', 'KLRB1',#NKT
#                    'CXCR5','CCR7',#memory T cell
#                    'CD6','IL7R', 'IL2RA', 'IKZF2',#Treg
#                    'GP1BA','SELL','IFNG','CXCR3','IL17A','IL4','GATA3',#T helper cell
#                    'CD33', 'ENTPD1',#MDSC
#                    'S100A8','S100A9','S100A12',#Neutrophil
#                    'CD68',  'CD163','MRC1','MSR1','CXCL10','CCL18', ## Macrophage (belong to monocyte)
#                    'PECAM1','VWF','MCAM','CD34','ESM1', ## Endothelial
#                    'ALDH1A1','KRT18', 'PROM1',## Cancer stem cell
#                    'HHIP','SFTPC','SFTPA','SFTPC','LAMP3',
#                    'MDK','SFTPB'
#                    
# )
new.cluster.ids <- c("Macrophage", "Fibroblast", "Endothelial cell", "T cell","NK cell","Smooth muscle cell",
                     "B cell","Endothelial cell","Macrophage","Macrophage","osteoclast","Mast cell")
names(new.cluster.ids) <- levels(scRNA_harmony)
scRNA_harmony <- RenameIdents(scRNA_harmony, new.cluster.ids)
DimPlot(scRNA_harmony, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()

A <- scRNA_harmony@meta.data$seurat_clusters
mapping <- c("0" = "Macrophage", "1" = "Fibroblast", "2" = "Endothelial cell","3" = "T cell","4" = "NK cell",
             "5" = "Smooth muscle cell","6" = "B cell","7" = "Endothelial cell",
             "8" = "Macrophage","9" = "Macrophage","10" = "osteoclast","11" = "Mast cell")
scRNA_harmony@meta.data$celltype <- mapping[match(A, names(mapping))]
save(scRNA_harmony,file = "scRNA_harmony新注释.rds")

Idents(scRNA_harmony)#之前选的这个分辨率RNA_snn_res.0.2,总计14cluster
scRNA_harmony$celltype
#修改seurat_clusters为Idents
scRNA_harmony$celltype = Idents(scRNA_harmony)

####1.12绘图
# 绘图
umap_integrated1 <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")
umap_integrated2 <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "group")
tsne_integrated3 <- DimPlot(scRNA_harmony, reduction = "tsne", label = TRUE)
umap_integrated4 <- DimPlot(scRNA_harmony, reduction = "umap", label = TRUE)
umap_integrated5 <- DimPlot(scRNA_harmony, reduction = "umap",split.by = "group")
# 合并图片
umap_tsne_integrated <- CombinePlots(list(umap_integrated2,tsne_integrated3,umap_integrated4,umap_integrated5),ncol=2)
# 将图片输出到画板
umap_tsne_integrated
# 保存图片
ggsave("umap_tsne_integrated.pdf",umap_tsne_integrated,wi=25,he=15)

#保存数据
save(scRNA_harmony,file = "scRNA_harmony新注释.Rdata")
load("scRNA_harmony新注释.Rdata")
ifnb=scRNA_harmony
  genes_to_check <- c("CD14","PDGFRA","SELE","CD3D","NCAM1","ACTA2","CD79A","CTSK","CST3")
#基因表达热图
FeaturePlot(ifnb, features =unique(genes_to_check), cols = c("grey", "red"),min.cutoff = "q10")+NoLegend()
#小提琴图
VlnPlot(
  ifnb,  
  features = genes_to_check,  #基因名
  pt.size = 0,  # 控制小提琴图中点的大小
  
  stack = TRUE,  # 控制小提琴图是否堆叠显示
  # split.by = 'stim',#分组
  same.y.lims = TRUE,  # 控制是否使用相同的 y 轴限制
  flip = FALSE  # 控制是否翻转小提琴图
) + NoLegend() + theme(axis.title.y = element_blank()) # 取消图例的显示
#直立柱状图
table(ifnb$orig.ident)
prop.table(table(Idents(ifnb)))  # 计算细胞类型的比例
table(Idents(ifnb), ifnb$orig.ident)  # 计算分组细胞类型的数量
Cellratio <- prop.table(table(Idents(ifnb), ifnb$orig.ident), margin = 2)  # 计算细胞类型相对于原始身份的比例，并将结果转换为数据框
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio) <- c("celltype","sample","ratio")
ggplot(Cellratio) + 
  geom_bar(aes(x =sample, y= ratio, fill = celltype),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))
#细胞比例图 ifnb=Fib
df <- table(Idents(ifnb), ifnb$orig.ident)
sum <- colSums(df)
df <- df/sum
print(df)



####2.细胞通讯----
table(ifnb@meta.data$group)
ifnb@meta.data$stim <- ifnb@meta.data$group
ifnb@meta.data$seurat_annotations <- ifnb@meta.data$celltype
ifnb.list <- SplitObject(ifnb,split.by = "group")
stim.object <- subset(ifnb,stim=="aspect losing")#取出STIM组
stim.data.input <- GetAssayData(stim.object, assay = "RNA", layer = "data")#取出data
stim.meta <- stim.object@meta.data[,c("seurat_annotations", "stim")] #取出部分meta.data，主要是celltpye
stim.meta$CellType %<>% as.vector(.)


####2.1、cellchat对象构建，需要两个数据####
#也可以是seurat对象，为了防止出错，可以先提取表达矩阵。
#第二个是metadata数据，包含分组和细胞类型即可。
stim.cellchat <- createCellChat(object = stim.data.input)#第一是标准化的表达矩阵
stim.cellchat <- addMeta(stim.cellchat, meta = stim.meta)#第二个是分组信息
stim.cellchat <- setIdent(stim.cellchat, ident.use = "seurat_annotations")#选择celltype分组
levels(stim.cellchat@idents)#查看下细胞类型
groupSize <- as.numeric(table(stim.cellchat@idents)) # 各种类型细胞数量
groupSize

stim.cellchat@DB <- CellChatDB.human ## 鼠的用CellChatDB.mouse（通路数据库）
# showDatabaseCategory(CellChatDB.human)### 看看数据库提供的信号通路有哪些？
dplyr::glimpse(CellChatDB.human$interaction)  ###看一下CellChatDB的基本结构

stim.cellchat <- subsetData(stim.cellchat, features = NULL)#如果取表达矩阵子集，则features为感兴趣的基因集合，可自定义。这里默认是所有基因都纳入分析) 
future::plan("multisession", workers = 10) #设置线程数，不要太大
stim.cellchat <- identifyOverExpressedGenes(stim.cellchat)####寻找高表达基因（配体——受体）
stim.cellchat <- identifyOverExpressedInteractions(stim.cellchat)###寻找高表达基因的相互作用（通路）
stim.cellchat <- projectData(stim.cellchat, PPI.human)#鼠的用PPI.mouse,将基因投射到PPI，原因就是基因是不发挥作用的，需要翻译成蛋白执行。


####2.2、cellchat分析####
# 参数需要斟酌
#推断配体-受体水平细胞通讯网络（结果储存在@net下面，有一个概率值和对应的pval）
#这一步也是CellChat比CellPhoneDB多的一步

#通过计算与每个信号通路相关的所有配体-受体相互作用的通信概率来推断信号通路水平上的通信概率。
stim.cellchat <- computeCommunProb(stim.cellchat,raw.use=T)
# 过滤掉小于10个细胞的胞间通讯网络，通讯中的细胞很少没有意义
stim.cellchat <- filterCommunication(stim.cellchat, min.cells = 10)
# 通过汇总所有相关的配体/受体，计算信号通路水平上的通信概率
stim.cellchat <- computeCommunProbPathway(stim.cellchat)
stim.cellchat <- aggregateNet(stim.cellchat)#计算聚合网络
# “netP”表示推断的信号通路的细胞间通信网络
stim.cellchat <- netAnalysis_computeCentrality(stim.cellchat, slot.name = "netP") 

#数据查看/保存
group1.net <- subsetCommunication(stim.cellchat)  ###细胞通讯结果
write.csv(group1.net, file = "group1_net_inter_raw.useT.csv")
#stim.cellchat.net <- subsetCommunication(stim.cellchat, sources.use = c(1,2), targets.use = c(4,5))##指定细胞
#stim.cellchat.net <- subsetCommunication(stim.cellchat, signaling = c("WNT", "TGFb"))#指定通路
#保存stim.cellchat分析结果
saveRDS(stim.cellchat,"stim.cellchat.rds")
# stim.cellchat=readRDS("stim.cellchat.rds")




####2.3、结果可视化####

#互作网络
par(mfrow = c(1,1))
netVisual_circle(stim.cellchat@net$count, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge= F, 
                 title.name = "Number of interactions")

netVisual_circle(stim.cellchat@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge= F, 
                 title.name = "Interaction weights/strength")
library(pheatmap)
library(RColorBrewer)
my_palette <- colorRampPalette(brewer.pal(9, "YlOrRd"))(100)
my_palette <- colorRampPalette(c( "white","#004d00"))(100)
pheatmap(stim.cellchat@net$weight,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "Cell Communication Heatmap",
         fontsize = 8,
         cellwidth = 15,
         cellheight = 15,
         color = my_palette,
         
)

#pathway选择感兴趣的通路进行可视化
#层级图
stim.cellchat@netP$pathways
pathway.show <-group1.net$pathway_name
pathway.show <- "THY1"#这里很关键，指定生物学通路，根据研究选择来解释生物学意义
# CSF-1和其他集落刺激因子能够促进巨噬细胞的增殖和分化，对其功能发挥起到重要作用。
# levels(stim.cellchat@idents)
#热图
netVisual_heatmap(stim.cellchat, signaling = pathway.show, color.heatmap = "Reds")




# #计算受配体对整个信号通路的贡献，并可视化单个配体-受体对介导的细胞-细胞通讯
netAnalysis_contribution(stim.cellchat, signaling = pathway.show)
# #可视化由单个配体-受体对介导的细胞间通讯
pairLR.CCl <- extractEnrichedLR(stim.cellchat, signaling = pathway.show, geneLR.return = FALSE)
# #提取对这个通路贡献最大的配体受体对来展示（也可以选择其他的配体受体对）
LR.show <- pairLR.CCl[1,] 
netVisual_individual(stim.cellchat, signaling = pathway.show, pairLR.use = LR.show, layout = "circle")
netVisual_individual(stim.cellchat, signaling = pathway.show, pairLR.use = LR.show, layout = "chord")


# levels(stim.cellchat@idents)
# #指定受体细胞和配体细胞
# #这里选择CD14 Mono，查看CD14 Mono配体和其他细胞的受体
# netVisual_bubble(stim.cellchat, 
#                  sources.use = "Fibroblast",#这里改细胞
#                  remove.isolate = FALSE,
#                  font.size=14)
# #选择淋巴细胞对应髓系细胞，sources和targets.use的选择
# p = netVisual_bubble(stim.cellchat, sources.use = c(1,2,5,6,7,11,13), #淋巴
#                      targets.use = c(3,4,8,10,12), remove.isolate = FALSE)
# p#淋巴对髓系的调节
# 
# 
# #制定CCL和CXCL这两个信号通路
# netVisual_bubble(stim.cellchat, sources.use = c(1,2,5,6,7,11,13), #淋巴
#                  targets.use = c(3,4,8,10,12), 
#                  signaling = c("CCL","CXCL"), remove.isolate = FALSE)
# 
# 
# ##参与某条信号通路的所有基因在细胞群中的表达情况展示（小提琴图和气泡图）
# plotGeneExpression(stim.cellchat, signaling = "MIF")
# library(RColorBrewer)
# # 定义颜色渐变
# colors <- brewer.pal(8, "Oranges")
# plotGeneExpression(stim.cellchat, signaling = "CCL", type = "dot", col = colors)
# 



#计算和可视化网络中心性评分
#主要注意sender和receiver
stim.cellchat <- netAnalysis_computeCentrality(stim.cellchat, slot.name = "netP")
netAnalysis_signalingRole_network(stim.cellchat, signaling = pathway.show, 
                                  width = 15, height = 6, font.size = 10)
#使用散点图在 2D 空间中可视化主要的发送者（源）和接收者（目标）。
netAnalysis_signalingRole_scatter(stim.cellchat)###ALL
netAnalysis_signalingRole_scatter(stim.cellchat, signaling = c("CXCL", "CCL"))###指定通路

#识别对某些细胞类群的输出和输入信号贡献最大的信号
netAnalysis_signalingRole_heatmap(stim.cellchat, pattern = "outgoing",width = 7,height = 20)
netAnalysis_signalingRole_heatmap(stim.cellchat, pattern = "incoming",width = 7,height = 20)
netAnalysis_signalingRole_heatmap(stim.cellchat, signaling = c("CXCL", "CCL"),pattern = "outgoing")
netAnalysis_signalingRole_heatmap(stim.cellchat, signaling = c("CXCL", "CCL"),pattern = "incoming")



####2.4.CTRL组cellchat分析####
ctrl.object <- subset(ifnb,stim=="normal")
ctrl.data.input <- GetAssayData(ctrl.object, assay = "RNA", slot = "data")
ctrl.meta = ctrl.object@meta.data[,c("seurat_annotations", "stim")] 
ctrl.meta$CellType %<>% as.vector(.)
ctrl.cellchat <- createCellChat(object = ctrl.data.input)
ctrl.cellchat <- addMeta(ctrl.cellchat, meta = ctrl.meta)
ctrl.cellchat <- setIdent(ctrl.cellchat, ident.use = "seurat_annotations")
ctrl.cellchat@DB <- CellChatDB.human 
ctrl.cellchat <- subsetData(ctrl.cellchat) 
future::plan("multisession", workers = 10) 
ctrl.cellchat <- identifyOverExpressedGenes(ctrl.cellchat)
ctrl.cellchat <- identifyOverExpressedInteractions(ctrl.cellchat)
ctrl.cellchat <- projectData(ctrl.cellchat, PPI.human)  

ctrl.cellchat <- computeCommunProb(ctrl.cellchat)
# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
ctrl.cellchat <- filterCommunication(ctrl.cellchat, min.cells = 10)

ctrl.cellchat <- computeCommunProbPathway(ctrl.cellchat)
ctrl.cellchat <- aggregateNet(ctrl.cellchat)
ctrl.cellchat <- netAnalysis_computeCentrality(ctrl.cellchat, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways

saveRDS(ctrl.cellchat,"ctrl.cellchat.rds")

netAnalysis_signalingRole_scatter(ctrl.cellchat)###ALL

#合并结果
object.list <- list(CTRL = ctrl.cellchat, STIM = stim.cellchat)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))


## 细胞间互作次数bar图
#比较两组互作数目
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
gg1 + gg2
dev.off()



## 细胞间互作次数网络图
#   红色为STIM组相比CTRL组互作次数和互作强度增加，线越粗表示差异越大；蓝色则表示减少。
# 两个数据集之间的细胞-细胞通信网络中的交互或交互强度的差异数量可以使用圆形图来可视化，其中红色边表示第二个数据集相比于第一个数据集增加的信号。
# pdf("netVisual_diffInteraction.pdf",height = 8,width = 8)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")
dev.off()


#数量与强度差异热图(主要看互作强度，看质不看量)
par(mfrow = c(1,1))
h1 <- netVisual_heatmap(cellchat)
h2 <- netVisual_heatmap(cellchat, measure = "weight")
h1+h2



#保守和特异性信号通路的识别与可视化
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
gg1 + gg2




diff.count <- cellchat@net$STIM$count - cellchat@net$CTRL$count
write.csv(cellchat@net$STIM$count, "output_STIMcount.csv", quote = F)
write.csv(cellchat@net$CTRL$count, "output_CTRLcount.csv", quote = F)

library(pheatmap)
pheatmap(diff.count,
         treeheight_row = "0",treeheight_col = "0",#不画树
         cluster_rows=T, 
         cluster_cols=T)

# cellchat里有丰富的“受体-配体”分析结果。结合自己的假设，设计合适的图形展示数据。
View(cellchat)
View(cellchat@LR[["STIM"]][["LRsig"]])

###3.细胞亚型注释####
####3.1成纤维细胞亚型####
sce = scRNA_harmony
Idents(sce)

Fib = subset(sce,idents=c("Fibroblast"))
table(Fib@meta.data$celltype)


# 创建SeuratObject对象
Fib_sce = CreateSeuratObject(counts = GetAssayData(Fib, assay="RNA", layer='counts'),  # 使用提取的细胞构建新的Seurat对象
                             meta.data = Fib@meta.data)  # 保留meta.data所有信息


#标注化、归一化、高变基因、pca
Fib_sce <- NormalizeData(Fib_sce) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)#对数据进行归一化、找高变基因、均一化、进行PCA降维


#重点！！！！！！！！！
#这里要注意是否选择去批次，可选可不选都能解释通（建议都跑一遍）
# 比如我这里是上皮细胞里边有癌细胞，本身存在很强的样本异质性，去了批次反而去掉了样本间差异.
# 免疫细胞也可以不去批次，也存在较强异质性
# 我这里就不运行
# Fib_sce <- RunHarmony(Fib_sce, group.by.var = "orig.ident")

#成纤维细胞降维聚类
Fib_sce=Fib
ElbowPlot(Fib_sce, ndims=50, reduction="pca")
Fib_sce <- FindNeighbors(Fib_sce, reduction = "pca", dims = 1:20)#reduction="harmony"
Fib_sce = FindClusters(Fib_sce,resolution = 0.2)
table(Fib_sce@meta.data$seurat_clusters)
# 0     1     2     3    4    5    6 
# 1511  826  408  106   66   58   31
Fib_sce <- RunUMAP(Fib_sce, reduction = "pca", dims = 1:20)##reduction="harmony"


#Fib_umap图_未注释
# Fib_sce$group
plot1 =DimPlot(Fib_sce, reduction = "umap",label = T,raster=FALSE) 
plot1
plot2 = DimPlot(Fib_sce, reduction = "umap", group.by='orig.ident',raster=FALSE) 
plot2
plot3 = DimPlot(Fib_sce, reduction = "umap",split.by = "group",label = T,raster=FALSE) 
plot3
plot4 = DimPlot(Fib_sce, reduction = "umap",group.by = "group",shuffle = T,raster=FALSE) 
plot4
#自己手动保存图片吧
dev.off()
VlnPlot(Fib_sce,features = "TIMP1")
FeaturePlot(Fib_sce, features = "CTHRC1", cols = c("grey", "red"),min.cutoff = "q10")+NoLegend()

#成纤维细胞亚型注释
markers <- FindAllMarkers(object = Fib_sce, test.use="wilcox" ,
                          only.pos = TRUE,
                          logfc.threshold = 0.25,min.pct = 0.25)
all. <- kers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val_adj<0.05)
#筛选出P<0.05的marker基因
top10_Fib = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top50_Fib = all.markers %>% group_by(cluster) %>% top_n(n = 50, wt = avg_log2FC)
View(top10_Fib)
write.csv(top10_Fib,"top10_Fib.csv",row.names = T)
write.csv(top50_Fib,"top50_Fib.csv",row.names = T)

#小提琴图
deg <- c("DLX5","OMD","XIST","CHI3L2","LINC01705","ADAMDEC1","RRM2","MKI67","CD3E","LCK",
         "FCRL5","CD79A","TPSAB1","TPSB2")
VlnPlot(Fib_sce,features = deg,pt.size = 0,stack = TRUE,same.y.lims = TRUE,flip = FALSE) + NoLegend() + theme(axis.title.y = element_blank()) 

#注释
new.cluster.ids <- c("Fib0", "Fib1", "Fib2","Fib3","Fib4","Fib5","Fib6")
names(new.cluster.ids) <- levels(Fib_sce)
Fib_sce <- RenameIdents(Fib_sce, new.cluster.ids)
Fib_sce$newcelltype <- paste("Fib", Fib_sce$seurat_clusters, sep = "")
DimPlot(Fib_sce, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()
#保存未注释的上皮细胞数据#
saveRDS(Fib_sce,file = "Fib.rds")
Fib <- readRDS("D:/lv/Article-AL/Fib.rds")




####3.2巨噬细胞亚型####
Mac = subset(sce,celltype==("Macrophage"))
table(Mac@meta.data$celltype)
Mac_sce = CreateSeuratObject(counts = GetAssayData(Mac, assay="RNA", layer='counts'),  # 使用提取的细胞构建新的Seurat对象
                             meta.data = Mac@meta.data)  # 保留meta.data所有信息
Mac_sce <- NormalizeData(Mac_sce) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)#对数据进行归一化、找高变基因、均一化、进行PCA降维
ElbowPlot(Mac_sce, ndims=50, reduction="pca")
Mac_sce <- FindNeighbors(Mac_sce, reduction = "pca", dims = 1:20)#reduction="harmony"
Mac_sce = FindClusters(Mac_sce,resolution = 0.2)
table(Mac_sce@meta.data$seurat_clusters)
# 0       1    2    3    4    5    6 
# 1635 1258 1158  868  230   52   44 
Mac_sce <- RunUMAP(Mac_sce, reduction = "pca", dims = 1:20)##reduction="harmony"
plot1 =DimPlot(Mac_sce, reduction = "umap",label = T,raster=FALSE) 
plot1
plot2 = DimPlot(Mac_sce, reduction = "umap", group.by='orig.ident',raster=FALSE) 
plot2
plot3 = DimPlot(Mac_sce, reduction = "umap",split.by = "group",label = T,raster=FALSE) 
plot3
plot4 = DimPlot(Mac_sce, reduction = "umap",group.by = "group",shuffle = T,raster=FALSE) 
plot4


#巨噬细胞亚型注释
markers <- FindAllMarkers(object = Mac_sce, test.use="wilcox" ,
                          only.pos = TRUE,
                          logfc.threshold = 0.25,min.pct = 0.25)
all.markers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val_adj<0.05)
top10_Mac = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top50_Mac = all.markers %>% group_by(cluster) %>% top_n(n = 50, wt = avg_log2FC)
View(top10_Mac)
write.csv(top10_Mac,"top10_Mac.csv",row.names = T)
write.csv(top50_Mac,"top50_Mac.csv",row.names = T)
top2_Mac = all.markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_log2FC)
deg <- top2_Mac$gene
VlnPlot(Mac_sce,features = deg,pt.size = 0,stack = TRUE,same.y.lims = TRUE,flip = FALSE) + NoLegend() + theme(axis.title.y = element_blank()) 
new.cluster.ids <- c("Mac0", "Mac1", "Mac2","Mac3","Mac4","Mac5","Mac6")
names(new.cluster.ids) <- levels(Mac_sce)
Mac_sce <- RenameIdents(Mac_sce, new.cluster.ids)
Mac_sce$newcelltype <- paste("Mac", Mac_sce$seurat_clusters, sep = "")
DimPlot(Mac_sce, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()

saveRDS(Mac_sce,file = "Mac.rds")
Mac <- readRDS("D:/lv/Article-AL/Mac.rds")

####3.4细胞通讯####
ifnb=merge(Fib_sce,y=Mac_sce)
ifnb <- JoinLayers(ifnb)
table(ifnb@meta.data$group)
ifnb@meta.data$stim <- ifnb@meta.data$group
ifnb@meta.data$seurat_annotations <- ifnb@meta.data$newcelltype
ifnb.list <- SplitObject(ifnb,split.by = "group")
stim.object <- subset(ifnb,stim=="aspect losing")#取出STIM组
ctrl.object <- subset(ifnb,stim=="normal")
levels(stim.cellchat@idents)#查看下细胞类型
groupSize <- as.numeric(table(stim.cellchat@idents)) # 各种类型细胞数量
groupSize
levels(ctrl.cellchat@idents)#查看下细胞类型
groupSize <- as.numeric(table(ctrl.cellchat@idents)) # 各种类型细胞数量
groupSize

#####3.4.1ctrl提取data----
ctrl.data.input <- GetAssayData(ctrl.object, assay = "RNA", layer = "data")
#提取metadata
ctrl.meta = ctrl.object@meta.data[,c("seurat_annotations", "stim")] 
ctrl.meta$CellType %<>% as.vector(.)
ctrl.cellchat <- createCellChat(object = ctrl.data.input)
ctrl.cellchat <- addMeta(ctrl.cellchat, meta = ctrl.meta)
ctrl.cellchat <- setIdent(ctrl.cellchat, ident.use = "seurat_annotations")
levels(ctrl.cellchat@idents)
# "Fib0" "Fib1" "Fib2" "Fib3" "Fib4" "Fib5" "Mac0" "Mac1" "Mac2" "Mac3" "Mac4" "Mac5" "Mac6"
as.numeric(table(ctrl.cellchat@idents)) 
#    2    826    1       61     2     24     1635   1257   1156    2     133     36     21
ctrl.cellchat@DB <- CellChatDB.human 
ctrl.cellchat <- subsetData(ctrl.cellchat) 
future::plan("multisession", workers = 10) 
ctrl.cellchat <- identifyOverExpressedGenes(ctrl.cellchat)
ctrl.cellchat <- identifyOverExpressedInteractions(ctrl.cellchat)
ctrl.cellchat <- projectData(ctrl.cellchat, PPI.human)  
ctrl.cellchat <- computeCommunProb(ctrl.cellchat)
ctrl.cellchat <- filterCommunication(ctrl.cellchat, min.cells = 10)
ctrl.cellchat <- computeCommunProbPathway(ctrl.cellchat)
ctrl.cellchat <- aggregateNet(ctrl.cellchat)
ctrl.cellchat <- netAnalysis_computeCentrality(ctrl.cellchat, slot.name = "netP") 

saveRDS(ctrl.cellchat,"ctrl亚型.cellchat.rds")

#####3.4.2stim提取数据----
stim.data.input <- GetAssayData(stim.object, assay = "RNA", layer = "data")
#提取metadata
stim.meta = stim.object@meta.data[,c("seurat_annotations", "stim")] 
stim.meta$CellType %<>% as.vector(.)
stim.cellchat <- createCellChat(object = stim.data.input)
stim.cellchat <- addMeta(stim.cellchat, meta = stim.meta)
stim.cellchat <- setIdent(stim.cellchat, ident.use = "seurat_annotations")
levels(stim.cellchat@idents)
# "Fib0" "Fib1" "Fib2" "Fib3" "Fib4" "Fib5" "Mac0" "Mac1" "Mac2" "Mac3" "Mac4" "Mac5" "Mac6"
as.numeric(table(stim.cellchat@idents)) 
#    2    826    1       61     2     24     1635   1257   1156    2     133     36     21
stim.cellchat@DB <- CellChatDB.human 
stim.cellchat <- subsetData(stim.cellchat) 
future::plan("multisession", workers = 10) 
stim.cellchat <- identifyOverExpressedGenes(stim.cellchat)
stim.cellchat <- identifyOverExpressedInteractions(stim.cellchat)
stim.cellchat <- projectData(stim.cellchat, PPI.human)  
stim.cellchat <- computeCommunProb(stim.cellchat)
stim.cellchat <- filterCommunication(stim.cellchat, min.cells = 10)
stim.cellchat <- computeCommunProbPathway(stim.cellchat)
stim.cellchat <- aggregateNet(stim.cellchat)
stim.cellchat <- netAnalysis_computeCentrality(stim.cellchat, slot.name = "netP")
saveRDS(stim.cellchat,"stim亚型.cellchat.rds")

###细胞通讯结果
group1.net <- subsetCommunication(stim.cellchat)  
write.csv(group1.net, file = "group1_net_inter_raw.useT.csv")

ctrl.cellchat <- readRDS("D:/lv/Article-AL/ctrl亚型.cellchat.rds")
stim.cellchat <- readRDS("D:/lv/Article-AL/stim亚型.cellchat.rds")

#####3.4.3细胞通讯可视化----
p1 <- netAnalysis_signalingRole_scatter(ctrl.cellchat)+ggtitle("FN")###ALL
p2 <- netAnalysis_signalingRole_scatter(stim.cellchat)+ggtitle("AL")
p1+p2

#合并结果
object.list <- list(CTRL = ctrl.cellchat, STIM = stim.cellchat)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))


## 细胞间互作次数bar图
#比较两组互作数目
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
gg1 + gg2
dev.off()



## 细胞间互作次数网络图
#   红色为STIM组相比CTRL组互作次数和互作强度增加，线越粗表示差异越大；蓝色则表示减少。
# 两个数据集之间的细胞-细胞通信网络中的交互或交互强度的差异数量可以使用圆形图来可视化，其中红色边表示第二个数据集相比于第一个数据集增加的信号。
# pdf("netVisual_diffInteraction.pdf",height = 8,width = 8)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")
dev.off()


#数量与强度差异热图(主要看互作强度，看质不看量)
par(mfrow = c(1,1))
h1 <- netVisual_heatmap(cellchat)
h2 <- netVisual_heatmap(cellchat, measure = "weight")
h1+h2



#保守和特异性信号通路的识别与可视化
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
gg1 + gg2




diff.count <- cellchat@net$STIM$count - cellchat@net$CTRL$count
write.csv(cellchat@net$STIM$count, "output_STIMcount.csv", quote = F)
write.csv(cellchat@net$CTRL$count, "output_CTRLcount.csv", quote = F)

library(pheatmap)
pheatmap(diff.count,
         treeheight_row = "0",treeheight_col = "0",#不画树
         cluster_rows=T, 
         cluster_cols=T)

# cellchat里有丰富的“受体-配体”分析结果。结合自己的假设，设计合适的图形展示数据。
View(cellchat)
View(cellchat@LR[["STIM"]][["LRsig"]])

####4.单细胞各种评分GSVA/AUCcell/AddModuleScore/ssGSEA等等####
######4.1、单细胞评分一：GSVA/ssGSEA####
library(Seurat)
library(gplots)
library(ggplot2) 
library(clusterProfiler)
library(org.Hs.eg.db)
library(GSVA) 
library(GSEABase)
sce <- scRNA_harmony
sce <- seurat_obj
DimPlot(sce)#umap图

#1、准备单细胞平均表达值矩阵
colnames(sce@meta.data)#查看meta.data信息
#获取celltype_epi的平均表达值
expr <-AverageExpression(sce ,
                         group.by = "FAP_status",#这里还可以是group/分组等等
                         assays = "RNA",
                         slot = "data")
expr=expr[[1]]
expr <- expr[rowSums(expr)>0,]  #选取非零基因
expr <- as.matrix(expr)#转换成matrix，GSVA分析需要用
head(expr)
write.csv(expr,file = 'AverageExpression.csv')
# 单细胞的GSVA还有一种方法就是直接取单细胞的data数据作GSVA，不过样本量大不推荐使用，其他打分可以代替
# expr <- as.data.frame(GetAssayData(sce, assay="RNA", layer ='data'))
cg = names(tail(sort(apply(expr, 1, sd)), 1000))  # 找到基因表达矩阵 `expr` 中标准差最高的 1000 个基因的名称
# `apply(expr, 1, sd)` 计算 `expr` 矩阵中每个基因（行）的标准差
pheatmap::pheatmap(cor(expr[cg, ]))  # 绘制热图显示这些基因表达的相关性
# `cor(...)` 计算这些基因表达数据之间的相关性矩阵
pheatmap::pheatmap(cor(expr[cg,]),
                   file = 'AverageExpression.pdf')
dev.off()



# 2、准备通路基因集；利用GSVA进行分析
# 可以直接下载gmt文件：
# https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H
library(msigdbr)
library(clusterProfiler)
library(GSEABase)
# install.packages("msigdbr")
all_gene_sets = msigdbr(species = "Homo sapiens",#Mus musculus
                        category='H') #从Msigdb中获取信号通路(C1-C7;H)，'H' 类别 (Hallmark gene sets)

# 将 all_gene_sets 数据框中的基因符号按基因集名称分组
gs = split(all_gene_sets$gene_symbol, all_gene_sets$gs_name)  
# 对每个基因集中的基因符号去重
gs = lapply(gs, unique)  # 对基因符号去重
head(gs)  
# 将基因集转换为 GeneSetCollection 对象
genesets  <- GeneSetCollection(mapply(function(geneIds, keggId) {  # 将基因集转换为 GeneSetCollection 对象
  GeneSet(geneIds, geneIdType = EntrezIdentifier(),         # 创建 GeneSet 对象，使用 EntrezIdentifier 作为基因 ID 类型
          collectionType = KEGGCollection(keggId),          # 使用 KEGGCollection 作为基因集类型
          setName = keggId)                                  # 设置基因集名称为 keggId
}, gs, names(gs)))                                          # gs 为基因 ID 列表，names(gs) 为基因集名称
genesets  # geneset
write.csv(expr,"expr.csv",row.names = T)
#替换第一列为行名
expr <- as.data.frame(expr)
rownames(expr) <- expr[, 1]
expr <- expr[, -1]
# 3、GSVA分析
gsva_result <- gsva(as.matrix(expr), genesets,  # expr 为表达矩阵，geneset 为基因集集合
                    mx.diff = FALSE,  # 使用标准化富集分数（NES），而不是最大差异
                    parallel.sz = 5,)  # 设置并行计算的线程数为 8

# 保存gsva分析所需要的结果
write.csv(gsva_result,file='gsva_result.csv')
head(gsva_result)
#gsva_result=read.csv("gsva_result.csv")

# 热图可视化1
library(pheatmap)
pheatmap(gsva_result)
pheatmap(gsva_result,show_rownames = F)#可视化
ggsave('pheatmap_by_GSVA_all.pdf',width = 7,height = 5)
# 可视化2
pheatmap(gsva_result, show_colnames = T, 
         scale = "row",angle_col = "45",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50))


#####4.1.2如何自定义基因集gmt文件进行打分?####
比较简单，我们用excel在电脑上随便打开一个gmt文件
然后我们在修改里边的内容，按照gmt的内容修改，第二列设置为NA就行，保存
最后读取我们自定义的基因集：
GeneSet_1 <- getGmt("./gmt文件/h.all.v6.2.symbols.gmt")

最后参照上边代码正常GSVA分析即可





#####4.2、单细胞评分二：AddModuleScore####
sce=scRNA_harmony
DimPlot(sce)#umap图


#加载h.all.v6.2.symbols的gmt基因集
library(clusterProfiler)  
Hallmarker <- read.gmt("D:/Downloads/h.all.v7.5.1.symbols.gmt")  # 读取 GMT 文件，包含基因集和基因信息
GeneSets <- split(Hallmarker$gene, Hallmarker$term)  # 将 Hallmarker 数据框中的基因按照基因集名称进行分组
names(GeneSets) <- unique(Hallmarker$term)  # 将 GeneSets 列表的名称设置为每个基因集的名称

# AddModuleScore评分
# 计算每个基因集中的基因在每个细胞中的平均表达值
sce <- AddModuleScore(object = sce, features = GeneSets, name = names(GeneSets))

# 可视化
FeaturePlot(sce,features = 'HALLMARK_TNFA_SIGNALING_VIA_NFKB1')
FeaturePlot(sce,features = 'HALLMARK_TNFA_SIGNALING_VIA_NFKB1',split.by = 'group' )
DotPlot(sce, features = c('HALLMARK_TNFA_SIGNALING_VIA_NFKB1'))

names(sce@meta.data)#
#后两个通路为 顶端连接和 顶端表面，根据自己研究选择通路(也可以自定义，根据其他文献的基因集来打分等)
dp <- DotPlot(sce, features = c('HALLMARK_TNFA_SIGNALING_VIA_NFKB1','HALLMARK_INFLAMMATORY_RESPONSE31',
                          'HALLMARK_IL6_JAK_STAT3_SIGNALING7','HALLMARK_INTERFERON_ALPHA_RESPONSE18',
                          'HALLMARK_INTERFERON_GAMMA_RESPONSE19','HALLMARK_ALLOGRAFT_REJECTION46'))
library(ggplot2)
p <- as.ggplot(dp) +
  scale_y_discrete(labels = c("HALLMARK_TNFA_SIGNALING_VIA_NFKB1" = "TNFα",
                              "HALLMARK_INFLAMMATORY_RESPONSE31" = "Inflammatory response",
                              'HALLMARK_IL6_JAK_STAT3_SIGNALING7'='IL-6'
                              ,'HALLMARK_INTERFERON_ALPHA_RESPONSE18'='Type I interferon',
                              'HALLMARK_INTERFERON_GAMMA_RESPONSE19'='Type II interferon',
                              "HALLMARK_ALLOGRAFT_REJECTION46" = "Graft rejective reaction"))

# 显示图形
print(p)

#通过gsea数据库选择C2的GOBP_CELL_CYCLE打分试试
cell_cycling <- msigdbr(species = "Homo sapiens", category = "C5") %>% 
  dplyr::filter(gs_name=="GOBP_CELL_CYCLE")

cycling_l <- list(cell_cycling=unique(cell_cycling$gene_symbol)) 
sce_T <- AddModuleScore(sce,features = cycling_l,name = "GOBP_CELL_CYCLE")
names(sce_T@meta.data)
VlnPlot(sce_T,features = 'GOBP_CELL_CYCLE1', pt.size = 0, adjust = 2)
DotPlot(sce_T, features = c('GOBP_CELL_CYCLE1'))



#自定义基因集打分#
proliferation = list(c('MKI67','IGF1','ITGB2','PDGFC','JAG1','PHGDH'))#增殖
migration = list(c('VIM','SNAI1','MMP9','AREG','ARID5B' ,'FAT1'))#转移
#增殖打分
proliferation_sce <- AddModuleScore(sce,
                                    features = proliferation,
                                    ctrl = 100,
                                    name = "proliferation1")
names(proliferation_sce@meta.data)
VlnPlot(proliferation_sce,features = 'proliferation11', pt.size = 0, adjust = 2)
DotPlot(proliferation_sce, features = c('proliferation11'))

#转移打分
migration_sce <- AddModuleScore(sce,
                                features = migration,
                                ctrl = 100,
                                name = "migration")
names(migration_sce@meta.data)
VlnPlot(migration_sce,features = 'migration1', pt.size = 0, adjust = 2)
DotPlot(migration_sce, features = c('migration1'))


#画UMAP图，将score映射到细胞
library(ggplot2)
mydata<- FetchData(migration_sce,vars = c("umap_1","umap_2","migration1","group"))

a <- ggplot(mydata,aes(x = umap_1,y =umap_2,colour = migration1))+
  geom_point(size = 1)+scale_color_gradientn(values = seq(0,1,0.2),
                                             colours = c('#333366',"#6666FF",'#CC3333','#FFCC33'))
a+ theme_bw() + theme(panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                      panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+facet_wrap(~group)

VlnPlot(sce,features = 'AUC', pt.size = 0, adjust = 2)

#####4.3、单细胞评分三：AUcell####
# https://bioconductor.org/packages/release/bioc/vignettes/AUCell/inst/doc/AUCell.html
# BiocManager::install("AUCell")
library(AUCell)
library(clusterProfiler)
library(ggplot2)
sce=scRNA_harmony
DimPlot(sce)#umap图


#选择基因集(这里只列举了3种选取GeneSets的方法)
# 1、(下载gmt文件或自定义)
Hallmarker <- read.gmt("D:/Downloads/h.all.v7.5.1.symbols.gmt")  # 读取 GMT 文件，包含基因集和基因信息
GeneSets <- split(Hallmarker$gene, Hallmarker$term)  # 将 Hallmarker 数据框中的基因按照基因集名称进行分组
#选取任意基因集进行打分
geneSets = GeneSets[c(2,4,6,8,10,12,14,16,18)]
geneSets = GeneSets[c(36:50)]
geneSets = GeneSets[c("HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                      "HALLMARK_HYPOXIA",
                      "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
                      "HALLMARK_TGF_BETA_SIGNALING",
                      "HALLMARK_IL6_JAK_STAT3_SIGNALING",
                      "HALLMARK_DNA_REPAIR",
                      "HALLMARK_G2M_CHECKPOINT",
                      "HALLMARK_APOPTOSIS",
                      "HALLMARK_NOTCH_SIGNALING",
                      "HALLMARK_P53_PATHWAY",
                      "HALLMARK_MYC_TARGETS_V1",
                      "HALLMARK_MYC_TARGETS_V2")]

#2、选取C7通路(包含了GO term)
library("msigdbr")
C7 = msigdbr(species = "Homo sapiens",#Mus musculus
             category='C7') #从Msigdb中获取信号通路(C1-C7;H)，'H' 类别 (Hallmark gene sets)
# 将 C7 数据框中的基因符号按基因集名称分组
geneSets = split(C7$gene_symbol, C7$gs_name) 
# geneSets = geneSets[c(1,3,5,7,9,11,13,15,17)]
geneSets = geneSets[c(10,15,20,25,80,120,500,600,701,855)]



# 3、选取上皮细胞signature进行打分
# 制作基因集文件
# devtools::install_github('immunogenomics/presto')
library(presto)#加快运行
celltype.markers <- FindAllMarkers(sce, assay = "RNA", only.pos = T)#差异分析
celltype.markers = celltype.markers %>% dplyr::select(gene, everything()) %>% subset(p_val_adj<0.05)
write.csv(celltype.markers,"Epi_all_allmarkers.csv",row.names = T)#保存
celltype.markers=read.csv("Epi_all_allmarkers.csv",header = T,row.names = 1)
top1000 = celltype.markers %>% group_by(cluster) %>% top_n(n = 1000, wt = avg_log2FC)
#拆分成基因集list
signatures <- split(top1000$gene, top1000$cluster)  




#获取data数据
exprMatrix =  GetAssayData(sce, assay = "RNA", layer = "data")
# 调用自定义函数plotGeneCount来绘制基因计数图，参数exprMatrix是表达矩阵
plotGeneCount(exprMatrix) # exprMatrix: 基因表达矩阵
dev.off()


# AUCell_buildRankings函数来构建细胞排名
cells_rankings <- AUCell_buildRankings(exprMatrix, splitByBlocks = TRUE)
#splitByBlocks=TRUE将数据分块以减少内存消耗
cells_rankings
# 显示细胞的排名结果
# 这样看更清楚
#View(cells_rankings@assays@data@listData$ranking)



#AUCell分析
#为了应对大数据的计算以及去噪，只有每个细胞表达量最高的前5%或10%的基因参与计算
#这一比例可以通过'aucMaxRank'参数调整
cells_AUC <- AUCell_calcAUC(geneSets, #geneSets OR signatures
                            cells_rankings, 
                            aucMaxRank=nrow(cells_rankings)*0.1)
# geneSets: 基因集列表，包含要分析的基因集合
# cells_rankings: 细胞排名矩阵，之前使用AUCell_buildRankings函数生成
# aucMaxRank: 用于计算AUC的最大排名阈值，默认设置为细胞总数的5%，可以增加


par(mfrow=c(3,3)) #3X3绘图
# 给每个基因集分配活性阈值
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)
# plotHist: 是否绘制直方图; assign: 是否自动分配细胞群
dev.off()

#热图
library(pheatmap)
aucMat <- getAUC(cells_AUC)
pheatmap(aucMat, show_colnames = F, scale = "row",color = colorRampPalette(c("navy", "white", "firebrick3"))(50))




#返回的数据结构包含软件选择的最佳阈值，其他阈值的返回结果(阈值参数与当前阈值下"on"的细胞数量)，软件返回的comment
cells_assignment$CAO_BLOOD_FLUZONE_AGE_05_14YO_7DY_DN$aucThr


warningMsg <- sapply(cells_assignment, function(x) x$aucThr$comment)#把comment循环取出
warningMsg[which(warningMsg!="")]#查看非空的comment
#看看是否判定为正态分布？
### "The AUC might follow a normal distribution (random gene-set?).  
###  The global distribution overlaps the partial distributions. "

# 展示每个geneset的最佳阈值
sapply(cells_assignment, function(x) x$aucThr$selected)



#画出对应geneset直方图
geneSetName <- rownames(cells_AUC)[grep("CAO_BLOOD_FLUZONE_AGE_05_14YO_7DY_DN", rownames(cells_AUC))]
par(mfrow=c(1,1)) 
AUCell_plotHist(cells_AUC[geneSetName,], aucThr=cells_assignment$BUCASAS_PBMC_FLUARIX_FLUVIRIN_CAUCASIAN_MALE_AGE_18_40YO_HIGH_RESPONDERS_1DY_3DY_POSITIVE_PREDICTIVE_OF_TITER$aucThr$selected)
abline(v=cells_assignment$`BUCASAS_PBMC_FLUARIX_FLUVIRIN_CAUCASIAN_MALE_AGE_18_40YO_HIGH_RESPONDERS_1DY_3DY_POSITIVE_PREDICTIVE_OF_TITER`$aucThr$selected)


#画出所有直方图
par(mfrow=c(3,3))
for(i in 1:length(cells_assignment)){  
  temp.name <- gsub(' (.*)','',names(cells_assignment)[i])  
  temp.cellname <- rownames(cells_AUC)[grep(temp.name, rownames(cells_AUC))]  
  AUCell_plotHist(cells_AUC[temp.cellname,], aucThr=cells_assignment[[i]]$aucThr$selected)  
  abline(v=cells_assignment[[i]]$aucThr$selected)
}




####AUcell##
#得到每个通路划分的阈值
selectedThresholds <- getThresholdSelected(cells_assignment)

# （表格和热图）
# 提取所有基因集的这些细胞，并将其转化为表格
cellsAssigned <- lapply(cells_assignment, function(x) x$assignment)
assignmentTable <- reshape2::melt(cellsAssigned, value.name="cell")
colnames(assignmentTable)[2] <- "geneSet"
head(assignmentTable)
# 转换为入射矩阵并绘制为直方图：
assignmentMat <- table(assignmentTable[,"geneSet"], assignmentTable[,"cell"])
assignmentMat[,1:2]



##进行on/off
selectedThresholds <- getThresholdSelected(cells_assignment)

dat = data.frame(sce@meta.data, sce@reductions$umap@cell.embeddings)
umap = data.frame(sce@reductions$umap@cell.embeddings)
umap = as.matrix(umap)
par(mfrow=c(1,1))
plot(umap, cex=.3)

assignmentTable[1:4,]

par(mfrow=c(3,3))
for(geneSetName in names(selectedThresholds)){
  colorPal_Neg <- grDevices::colorRampPalette(c("black","blue", "skyblue"))(5)#处于off状态下的物种颜色
  colorPal_Pos <- grDevices::colorRampPalette(c("pink", "magenta", "red"))(5)#处于on状态下的物种颜色
  # 将细胞按照on和off拆开
  passThreshold <- getAUC(cells_AUC)[geneSetName,] >  selectedThresholds[geneSetName]
  if(sum(passThreshold) >0 )  {
    aucSplit <- split(getAUC(cells_AUC)[geneSetName,], passThreshold)
    cellColor <- c(setNames(colorPal_Neg[cut(aucSplit[[1]], breaks=5)], names(aucSplit[[1]])),
                   setNames(colorPal_Pos[cut(aucSplit[[2]], breaks=5)], names(aucSplit[[2]])))
    plot(umap, main=geneSetName,
         sub="Pink/red cells pass the threshold",
         col=cellColor[rownames(umap)], pch=16)
  }
}





##挑选通路可视化on/off
par(mfrow=c(2,3))
###这里的tSNE是广义上的降维结果
AUCell_plotTSNE(tSNE=umap, exprMat=exprMatrix, 
                cellsAUC=cells_AUC[c(1,9),], thresholds=selectedThresholds[c(1,9)])

##挑选通路可视化其他方法ggplot
geneSet <- "GSE16450_CTRL_VS_IFNA_6H_STIM_IMMATURE_NEURON_CELL_LINE_DN"
aucs <- as.numeric(getAUC(cells_AUC)[geneSet, ])
sce$AUC  <- aucs
#library(ggplot2)
#library(viridis)
par(mfrow=c(1,1))
library(ggraph)
ggplot(data.frame(sce@meta.data, sce@reductions$umap@cell.embeddings), aes(umap_1, umap_2, color=AUC)
) + geom_point( size=1.5
) + scale_color_viridis(option="A")  + theme_light(base_size = 15)+labs(title = "ANDERSON_BLOOD_CN54GP140_ADJUVANTED_WITH_GLA_AF_AGE_18_45YO_LOW_IGM_RESPONDERS_6HY_1DY_UP")+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))+
  theme(plot.title = element_text(hjust = 0.2))





VlnPlot(sce,features = 'AUC', pt.size = 0, adjust = 2)
#####4.4细菌鉴定####
#细菌
VlnPlot(scRNA_harmony,features = "RRS")
VlnPlot(scRNA_harmony,features = "RRL")
VlnPlot(scRNA_harmony,features = "POLA")
VlnPlot(scRNA_harmony,features = "MURC")
VlnPlot(scRNA_harmony,features = "MURD")
#真菌
VlnPlot(scRNA_harmony,features = "ITS")
VlnPlot(scRNA_harmony,features = "RPL28")
VlnPlot(scRNA_harmony,features = "RPL18")
#病毒
VlnPlot(scRNA_harmony,features = "RDRP")
VlnPlot(scRNA_harmony,features = "MCRA")
#金葡菌
VlnPlot(scRNA_harmony,features = "COA")
VlnPlot(scRNA_harmony,features = "MECA")
VlnPlot(scRNA_harmony,features = "TST")
#大肠埃希菌
VlnPlot(scRNA_harmony,features = "BLA")
VlnPlot(scRNA_harmony,features = "KAN")
VlnPlot(scRNA_harmony,features = "CAT")
#奈瑟氏菌
VlnPlot(scRNA_harmony,features = "PORA")
VlnPlot(scRNA_harmony,features = "PONA")
VlnPlot(scRNA_harmony,features = "OPA")
#结核分枝分枝杆菌
VlnPlot(scRNA_harmony,features = "IS110")
VlnPlot(scRNA_harmony,features = "MTBA")
VlnPlot(scRNA_harmony,features = "ESXA")
#沙门氏菌
VlnPlot(scRNA_harmony,features = "INVA")
VlnPlot(scRNA_harmony,features = "SIPA")
VlnPlot(scRNA_harmony,features = "FLIC")
#厌氧菌
VlnPlot(scRNA_harmony,features = "INLA")
VlnPlot(scRNA_harmony,features = "HLY")
VlnPlot(scRNA_harmony,features = "PRFA")
#李斯特菌
VlnPlot(scRNA_harmony,features = "FRDA")
VlnPlot(scRNA_harmony,features = "TCDA")
VlnPlot(scRNA_harmony,features = "CAT")


install.packages("metacoder")
# 安装并加载相关包
install.packages("phyloseq") # 如果没有安装的话
library(phyloseq)

# 假设你已经有了一个phyloseq对象，其中包含了OTU表
# # 例如：
# genes_of_interest <- c("CD14","CD68")
# expression_data <- FetchData(scRNA_harmony, vars = genes_of_interest)
# # 获取每个样本的总丰度
# genes_of_interest <- c("COA", "MECA", "BLA", "KAN", "DOTA", "IGMA","LACZ", "EMM","OPRL", "EXOS","PORA", "OPA")
# #金葡菌，大肠杆菌，链球菌，假单胞菌，奈瑟菌
# expression_data <- as.numeric(expression_data)
# expression_data <- c("0","0","0","0","0","0","0","0","0","0","0","0")
# pheatmap(expression_data, 
#          scale = "row",         # 对每一行（基因）进行标准化
#          clustering_distance_rows = "euclidean",   # 行的聚类方法
#          clustering_distance_cols = "euclidean",   # 列的聚类方法
#          clustering_method = "complete",            # 聚类方法
#          show_rownames = TRUE,  # 显示基因名
#          show_colnames = TRUE,  # 显示细胞名
#          color = colorRampPalette(c("blue", "white", "red"))(50)  # 热图颜色从蓝色到红色
# )

# 假设有 10 个基因和 10 个样本（你可以根据需要调整大小）
genes_of_interest <- c("COA","MECA","BLA","KAN","DOTA","IGMA","LACZ","EMM","OPRL","EXOS","PORA","OPA","VIM")
Sample <- c("AL","NO")
num_genes <- 2
num_samples <- 13

# 创建一个全为空的矩阵，可以是 NA 或 0
expression_data <- matrix(0, nrow = num_genes, ncol = num_samples)

# 设置行名和列名
rownames(expression_data) <- paste(Sample,sep = "_")
colnames(expression_data) <- paste(genes_of_interest, sep = "_")
expression_data[,13] <- 100
expression_data[is.na(expression_data)] <- 0
library(pheatmap)
pheatmap(expression_data, 
         scale = "none",             # 不进行缩放
         color = colorRampPalette(c("white", "red"))(10),  # 设置颜色为白色
         cluster_rows = FALSE,       # 不进行行聚类
         cluster_cols = FALSE,       # 不进行列聚类
         show_rownames = TRUE,       # 显示基因名称
         show_colnames = TRUE        # 显示样本名称
         )
#亚型注释 
Fib <- readRDS("D:/lv/Article-AL/Fib.rds")
Mac <- readRDS("D:/lv/Article-AL/Mac.rds")
DimPlot(Fib_sce,reduction = "umap")
DimPlot(Mac,reduction = "umap")
DimPlot(Mac, reduction = "umap",split.by = "group",label = T,raster=FALSE) 
DimPlot(Fib_sce, reduction = "umap",split.by = "group",label = T,raster=FALSE) 

#FAP阳性细胞所占比例
fap_positive_cells <- WhichCells(Fib_sce, expression = FAP > 0)
fap_fibroblast_ratio <- length(fap_positive_cells) / length(Fib_sce$group) * 100
# fap_fibroblast_ratio1 <- length(fap_positive_cells) / length(Cells(Fib_sce)) * 100


FibAL <- subset(Fib, subset = group == "aspect losing")
FAPAL_positive_cells <- WhichCells(FibAL, expression = FAP > 3)
FAPAL_fibroblast_ratio <- length(FAPAL_positive_cells) / length(FibAL$group) * 100


FibFN <- subset(Fib, subset = group == "normal")
FibFN_positive_cells <- WhichCells(FibFN, expression = FAP > 3)
FibFN_fibroblast_ratio <- length(FibFN_positive_cells) / length(FibFN$group) * 100


FAPAL_fibroblast_ratio
FibFN_fibroblast_ratio

#
FibAL <- subset(scRNA_harmony, subset = group == "aspect losing")
FAPAL_positive_cells <- WhichCells(FibAL, expression = FAP > 1)
FAPAL_fibroblast_ratio <- length(FAPAL_positive_cells) / length(FibAL$group) * 100


FibFN <- subset(scRNA_harmony, subset = group == "normal")
FibFN_positive_cells <- WhichCells(FibFN, expression = FAP > 1)
FibFN_fibroblast_ratio <- length(FibFN_positive_cells) / length(FibFN$group) * 100


FAPAL_fibroblast_ratio
FibFN_fibroblast_ratio

#画饼图 Fib=Mac
cell_groups <- Fib$newcelltype
group_counts <- table(cell_groups)
group_df <- as.data.frame(group_counts)
colnames(group_df) <- c("Group", "Count")
library(ggplot2)

# 绘制饼图
ggplot(group_df, aes(x = "", y = Count, fill = Group)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  theme_void() +
  ggtitle("Cell Group Proportions in Fib") +
  theme(legend.title = element_blank())

a <- c("9580","217045")
b <- c('Red','Green')
c <- c('lightcoral','lightgreen')
a <- as.numeric(a)
pct <- round(a/sum(a)*100)
b2 <- paste(b,'',pct,'%',sep = '')
pie(a,labels = b2,main = 'The proportion of red areas',col = c)

a <- c("20125","22805")
b <- c('Red','Green')
c <- c('lightcoral','lightgreen')
a <- as.numeric(a)
pct <- round(a/sum(a)*100)
b2 <- paste(b,'',pct,'%',sep = '')
pie(a,labels = b2,main = 'The proportion of red areas',col = c)


#####巨噬细胞亚型鉴定
Mac <- readRDS("D:/lv/Article-AL/Mac.rds")
DimPlot(Mac)
str(Mac)
#M1
VlnPlot(Mac,features = "CD14")
VlnPlot(Mac,features = "IL1B")
VlnPlot(Mac,features = "CD80")
VlnPlot(Mac,features = "CD86")
VlnPlot(Mac,features = "CD163")
#0-4,M0;5,M1,
#M2
VlnPlot(Mac,features = "ARG1")
VlnPlot(Mac,features = "MRC1")
VlnPlot(Mac,features = "IL10")
VlnPlot(Mac,features = "FCER2")
VlnPlot(Mac,features = "CD36")
##
M1 <- subset(Mac,subset=newcelltype=="Mac5")
VlnPlot(M1,features = "FNTA")

library(Seurat)
library(ggplot2)
FNTA_expr <- FetchData(M1, vars = "FNTA")
FNTA_expr$orig.ident <- M1$orig.ident
# ggplot(FNTA_expr, aes(x = orig.ident, y = FNTA)) +
#   geom_bar(stat = "identity") +
#   xlab("orig.ident") +
#   ylab("FNTA Expression") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
#   ggtitle("Expression of FNTA by orig.ident")
library(grid)
ggplot(FNTA_expr, aes(x = orig.ident, y = FNTA)) +
  geom_bar(stat = "identity", fill = "lightblue", color = "lightblue", width = 0.7) +  # 设置柱子的颜色为浅蓝色，添加边框
  xlab("orig.ident") +  # x轴标签
  ylab("FNTA Expression") +  # y轴标签
  ggtitle("Expression of FNTA by orig.ident") +  # 图形标题
  theme_minimal() +  # 使用简洁的主题
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, color = "black", face = "bold"),  # x轴文字加粗
    axis.text.y = element_text(size = 12, color = "black"),  # y轴文字加粗
    axis.title.x = element_text(size = 14, face = "bold", color = "black"),  # x轴标题字体设置
    axis.title.y = element_text(size = 14, face = "bold", color = "black"),  # y轴标题字体设置
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5, color = "black"),  # 标题设置
    panel.grid.major = element_blank(),  # 去除主要网格线
    panel.grid.minor = element_blank(),  # 去除次要网格线
    axis.line = element_line(color = "black", size = 1)  # 保留坐标轴线（黑色）
  ) +
  # 添加箭头到坐标轴
  annotation_custom(
    grob = grid::linesGrob(
      x = c(0.95, 1.05), y = c(0, 0),
      gp = gpar(col = "black", lwd = 2)
    ),
    xmin = 1, xmax = 1.05, ymin = -Inf, ymax = Inf  # 设置箭头位置
  )




FNTB_expr <- FetchData(M1, vars = "FNTB")
FNTB_expr$orig.ident <- M1$orig.ident
ggplot(FNTB_expr, aes(x = orig.ident, y = FNTB)) +
  geom_bar(stat = "identity", fill = "lightblue", color = "lightblue", width = 0.7) +  # 设置柱子的颜色为浅蓝色，添加边框
  xlab("orig.ident") +  # x轴标签
  ylab("FNTB Expression") +  # y轴标签
  ggtitle("Expression of FNTB by orig.ident") +  # 图形标题
  theme_minimal() +  # 使用简洁的主题
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, color = "black", face = "bold"),  # x轴文字加粗
    axis.text.y = element_text(size = 12, color = "black"),  # y轴文字加粗
    axis.title.x = element_text(size = 14, face = "bold", color = "black"),  # x轴标题字体设置
    axis.title.y = element_text(size = 14, face = "bold", color = "black"),  # y轴标题字体设置
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5, color = "black"),  # 标题设置
    panel.grid.major = element_blank(),  # 去除主要网格线
    panel.grid.minor = element_blank(),  # 去除次要网格线
    axis.line = element_line(color = "black", size = 1)  # 保留坐标轴线（黑色）
  ) +
  # 添加箭头到坐标轴
  annotation_custom(
    grob = grid::linesGrob(
      x = c(0.95, 1.05), y = c(0, 0),
      gp = gpar(col = "black", lwd = 2)
    ),
    xmin = 1, xmax = 1.05, ymin = -Inf, ymax = Inf  # 设置箭头位置
  )

##修改柱子名称，改顺序
FNTA_expr$orig.ident <- factor(FNTA_expr$orig.ident, levels = c("no", "al"))

# 绘制图形
ggplot(FNTA_expr, aes(x = orig.ident, y = FNTA)) +
  geom_bar(stat = "identity", fill = "lightblue", color = "lightblue", width = 0.7) +  # 设置柱子的颜色为浅蓝色，添加边框
  xlab("Condition") +  # 更改 X 轴标签
  ylab("FNTA Expression") +  # y轴标签
  ggtitle("Expression of FNTA by orig.ident") +  # 图形标题
  scale_x_discrete(labels = c("al" = "AL", "no" = "FN")) +  # 修改 x 轴标签
  theme_minimal() +  # 使用简洁的主题
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, color = "black", face = "bold"),  # x轴文字加粗
    axis.text.y = element_text(size = 12, color = "black"),  # y轴文字加粗
    axis.title.x = element_text(size = 14, face = "bold", color = "black"),  # x轴标题字体设置
    axis.title.y = element_text(size = 14, face = "bold", color = "black"),  # y轴标题字体设置
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5, color = "black"),  # 标题设置
    panel.grid.major = element_blank(),  # 去除主要网格线
    panel.grid.minor = element_blank(),  # 去除次要网格线
    axis.line = element_line(color = "black", size = 1)  # 保留坐标轴线（黑色）
  )






#M0
M0 <- subset(Mac, subset = newcelltype %in% c("Mac0", "Mac1", "Mac2", "Mac3", "Mac4"))
VlnPlot(M0,features = "FNTA")
FNTA_expr <- FetchData(M0, vars = "FNTA")
FNTA_expr$orig.ident <- M0$orig.ident
ggplot(FNTA_expr, aes(x = orig.ident, y = FNTA)) +
  geom_bar(stat = "identity") +
  xlab("orig.ident") + 
  ylab("FNTA Expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  ggtitle("Expression of FNTA by orig.ident")

FNTB_expr <- FetchData(M0, vars = "FNTB")
FNTB_expr$orig.ident <- M0$orig.ident
ggplot(FNTB_expr, aes(x = orig.ident, y = FNTB)) +
  geom_bar(stat = "identity") +
  xlab("orig.ident") + 
  ylab("FNTB Expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  ggtitle("Expression of FNTB by orig.ident")










































