#Deciphering the cellular and metabolic landscape 
#of lymph node metastasis in breast cancer 
#using single-cell and spatial multi-omics

################PART1: scRNA-seq atlas plotting################
##data pre-processing
#GSE225600  
#scRNA-seq process
options(stringsAsFactors = F)
library(dplyr)
library(Seurat)
library(patchwork)

##load
setwd("./GSE225600/")
counts<-Read10X(data.dir = "GSE225600_sc",gene.column = 1)
data<-CreateSeuratObject(counts,
                         project = "GSE225600")
data

##QC
data[["percent.mt"]]<-PercentageFeatureSet(data,pattern = "^MT-")

data_1<-subset(data,subset=(nCount_RNA < 16959.38) & (nFeature_RNA < 3479.302)  
               & (percent.mt<10))

data_1<-NormalizeData(data_1,
                      normalization.method = "LogNormalize",
                      scale.factor = 10000)

data_1<-FindVariableFeatures(data_1)
data_1<-ScaleData(data_1,features = VariableFeatures(data_1))#你确认一下，这部分我记得应该是用全部基因？
data_1<-RunPCA(data_1,features = VariableFeatures(data_1),
               npcs = 50)

##PT &LN classification
data_1$group<-NA
data_1$sampleID<-NA

primary<-paste("T",c(2,3,6,7),sep="")
metastasis<-paste("L",c(2,3,6,7),sep="")

for (i in 1:nrow(data_1@meta.data)){
  a<-strsplit(rownames(data_1@meta.data)[i],"-")
  #cell<-sapply(a, "[",1)
  data_1$sampleID[i]<-sapply(a,"[",2)
  
  data_1$group[i]<-ifelse(data_1$sampleID[i] %in% primary,
                          "primary","metastasis")
  data_1$sampleID[i]<-
    switch(data_1$sampleID[i],
           T2="GSM7050925",
           T3="GSM7050926",
           T6="GSM7050927",
           T7="GSM7050928",
           L2="GSM7050929",
           L3="GSM7050930",
           L6="GSM7050931",
           L7="GSM7050932")
  print(i)
}

Idents(data_1_m)<-"sampleID" 
save(data_1,data_1_p,data_1_m,file="GSE225600_PCA_PM_barcode.RData")


#GSE188807
##load
library(tidyverse)
library(Seurat)
library(patchwork)

setwd("F:/Metastasis_Pseudotime/lymph metastasis/SC/GSE188807")
dir="F:/Metastasis_Pseudotime/lymph metastasis/SC/GSE188807"
samples=list.files(dir)
seurat_list=list()
for (sample in samples){
  data<-Read10X(data.dir = sample)
  seurat_data<-CreateSeuratObject(data,project=sample)
  seurat_list[[sample]]<-seurat_data
}
seurat_merge<-merge(seurat_list[[1]],
                    seurat_list[[2:length(seurat_list)]],
                    add.cell.ids=names(seurat_list))
dim(seurat_merge) 

save(seurat_merge,file = "GSE188807_seurat_raw.RData")


load("./GSE188807_seurat_raw.RData")
data<-seurat_merge
##QC
data[["percent.mt"]]<-PercentageFeatureSet(data,pattern = "^MT-")

data_1<-subset(data,subset=(nCount_RNA > 200)&(nCount_RNA < 8768.753)
               & (nFeature_RNA > 200)&(nFeature_RNA < 2197.655)
               & (percent.mt <20))
dim(data_1) 

data_2<-NormalizeData(data_1,
                      normalization.method = "LogNormalize",
                      scale.factor = 10000)

data_2<-FindVariableFeatures(data_2)
data_2<-ScaleData(data_2,features = VariableFeatures(data_2))
data_2<-RunPCA(data_2,features = VariableFeatures(data_2),
               npcs = 50)

data_2@meta.data$group<-"metastasis"
data_2@meta.data$sampleID<-data_2@meta.data$orig.ident
data_2@meta.data$orig.ident<-"GSE188807"
save(data_2,file="GSE188807_PCA_PM.RData")

#GSE195861
dir<-"./vGSE195861"
setwd(dir)
samples<-list.files(dir)
seurat_list<-list()

for (sample in samples){
  data<-Read10X(data.dir = sample)
  seurat_data<-CreateSeuratObject(data,project=sample)
  seurat_list[[sample]]<-seurat_data
}


save(data,file="GSE195861_raw.RData")
##QC
load("GSE195861_raw.RData")
for (i in 1:length(scelist)){
  data<-scelist[[i]]
  data[["percent.mt"]]<-PercentageFeatureSet(data,pattern = "^MT-")
  data<-subset(data,subset = (nFeature_RNA > 100) &
                 (percent.mt <20))
  scelist[[i]]<-data
}

scelist_1<-lapply(scelist,function(sce){
  sce<-NormalizeData(sce,
                     normalization.method = "LogNormalize",
                     scale.factor = 10000)
  sce<-FindVariableFeatures(sce)
  sce<-ScaleData(sce,features = VariableFeatures(sce))
  sce<-RunPCA(sce,
              features = VariableFeatures(sce),
              npcs = 50)
  sce<-FindNeighbors(sce) %>% FindClusters() 
})


library(glmGamPoi)
library(DoubletFinder)

options(future.globals.maxSize = 5000 * 1024^2) 

scelist_2<-list()
for (i in 1:length(scelist_1)){
  data<-scelist_1[[i]]
  ###设置参数，寻找最优pK值
  sweep.res.list <- paramSweep(data, PCs = 1:20, sct = T) 
  ###对参数扫描的结果进行汇总，计算每种pN和pK组合下的双细胞检测指标
  #GT=F,没有提供真实双细胞标记
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  ###对汇总结果按照真实双胞胎比例（BCreal）进行升序排序，确定最佳参数组合
  sweep.stats[order(sweep.stats$BCreal),]
  ###找到最优的pK参数值，并提取全局最优pK
  bcmvn <- find.pK(sweep.stats)
  pK<-bcmvn[which.max(bcmvn$BCmetric),"pK"]
  pK<-as.numeric(as.character(pK)) #0.04
  
  ###根据单细胞数据的细胞数量来估计双细胞的比例
  ###DoubletRate表示每5000个细胞中有多少个双细胞
  ###这里假设每增加1000个细胞，双细胞比率就增加千分之8
  DoubletRate = ncol(data)*8*1e-6 
  
  ###估计单细胞数据中同源双细胞的比例,
  ###modelHomotypic会根据给定的聚类标签来模拟生成一些同源双细胞，
  ###并计算它们在所有双细胞中所占的比例
  homotypic.prop <- modelHomotypic(data$seurat_clusters) 
  
  ###计算期望的异源双细胞数量
  nExp_poi <- round(DoubletRate*nrow(data@meta.data)) #总双细胞数量
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop)) #异源双细胞数量
  
  ###使用DoubletFinder算法来检测和去除单细胞数据中的异源双细胞
  scRNA <- doubletFinder(data, 
                         PCs = 1:20, 
                         pK = pK, 
                         nExp = nExp_poi.adj, 
                         reuse.pANN = F, sct =T)
  names(scRNA@meta.data)[8]<-"DF"
  scRNA.singlet <- subset(scRNA, 
                          subset = DF == "Singlet")
  
  tag<-colnames(scelist_1[[i]]) %in% colnames(scRNA.singlet)
  scelist_2[[i]]<-scelist_1[[i]][,tag]
}

for (i in 1:length(scelist_2)){
  sce<-seurat_list[[i]] 
  sce_1<-scelist_2[[i]] 
  tag<-colnames(sce) %in% colnames(sce_1)
  sce<-sce[,tag]
  seurat_list[[i]]<-sce
}
seurat_merge<-merge(seurat_list[[1]],
                    seurat_list[2:length(seurat_list)],
                    add.cell.ids=names(seurat_list))

seurat_merge_1<-NormalizeData(seurat_merge,
                              normalization.method = "LogNormalize",
                              scale.factor = 10000)
seurat_merge_1<-FindVariableFeatures(seurat_merge_1)
seurat_merge_1<-ScaleData(seurat_merge_1,features=VariableFeatures(seurat_merge_1))
seurat_merge_1<-RunPCA(seurat_merge_1,features = VariableFeatures(seurat_merge_1),npcs = 50)

primary<-c("GSM5852276","GSM5852278","GSM5852280",
           "GSM5852282","GSM5852284","GSM5852286")

data_3$group<-NA
data_3$sampleID<-NA
for (i in 1:nrow(data_3@meta.data)){
  sample<-colnames(data_3)[i]
  list<-strsplit(sample,split = "_")
  data_3$sampleID[i]<-sapply(list,"[",1)
  data_3$group[i]<-ifelse(data_3$sampleID[i] %in% primary,
                          "primary","metastasis")
  data_3$orig.ident[i]<-"GSE195861"
}
save(data_3,file="GSE195861_PCA_PM.RData")

#GSE161529
dir="./GSE161529/paired tumor and LN"
setwd(dir)
samples<-list.files(dir)
seurat_list<-list()
for (sample in samples){
  data<-Read10X(data.dir = sample)
  seurat_data<-CreateSeuratObject(data,
                                  project = sample)
  seurat_list[[sample]]<-seurat_data
}

##QC
for (i in 1:length(seurat_list)){
  data<-seurat_list[[i]]
  data[["percent.mt"]]<-PercentageFeatureSet(data,pattern = "^MT-")
  seurat_list[[i]]<-data
}

##不同样本不同标准
data<-seurat_list[[13]] #[1,14]
levels(data)

data<-subset(data,subset = (percent.mt <20)&
               (nCount_RNA < 5000)&
               (nFeature_RNA > 300) & (nFeature_RNA < 1700))
seurat_list[[13]]<-data

samples<-names(seurat_list)
seurat_list_1<-list()
for (i in 1:length(seurat_list)){
  sample<-samples[i]
  seurat_list_1[[sample]]<-NormalizeData(seurat_list[[sample]],
                                         normalization.method = "LogNormalize",
                                         scale.factor = 10000)
  seurat_list_1[[sample]]<-FindVariableFeatures(seurat_list_1[[sample]],
                                                selection.method = "vst")
}

##
###highly variable in multiple experiments
top_features<-SelectIntegrationFeatures(seurat_list_1,nfeatures = 2000)

###find anchors and integrate datasets
anchors<-FindIntegrationAnchors(seurat_list_1,
                                anchor.features = 2000,
                                scale = T,
                                normalization.method = "LogNormalize",
                                reduction = "cca",dims = 1:30)
seurat_list_2<-IntegrateData(anchors,
                             normalization.method = "LogNormalize")

#active.assay="integrated"
seurat_list_2<-ScaleData(seurat_list_2,
                         features = top_features)

data_4<-RunPCA(seurat_list_2,
               features =top_features,
               npcs = 50)

##
for (i in 1:nrow(data_4@meta.data)){
  a<-strsplit(data_4$orig.ident[i],split = "-")
  state<-sapply(a, "[",3)
  data_4$group[i]<-ifelse(state=="LN","metastasis","primary")
  data_4$sampleID[i]<-data_4$orig.ident[i]
}
data_4$orig.ident<-"GSE161529"

save(data_4,file="GSE161529_PCA_PM.RData")




#GSE167036
library(readr)
library(data.table)

###set working directory
csv_folder <- "F:/Metastasis_Pseudotime/lymph metastasis/SC/GSE167036/csv"
tsv_folder <- "F:/Metastasis_Pseudotime/lymph metastasis/SC/GSE167036/tsv"  # 替换为你的TSV文件夹路径

###
csv_files <- list.files(csv_folder, pattern = "\\.csv$", full.names = TRUE)

###CSV->TSV
for (csv_file in csv_files){
  data <- read_csv(csv_file)
  file_name <- tools::file_path_sans_ext(basename(csv_file))
  tsv_path <- file.path(tsv_folder, paste0(file_name, ".tsv"))
  write.table(data, file = tsv_path, sep = "\t", quote = FALSE, row.names = FALSE)
}

##]
dir<-"./GSE167036/"
data<-Read10X(data.dir = dir)
sce<-CreateSeuratObject(counts = data,
                        project= "GSE167036")

##filtered count data
data_5<-NormalizeData(sce,
                      normalization.method = "LogNormalize",
                      scale.factor = 10000)
data_5<-FindVariableFeatures(data_5)
data_5<-ScaleData(data_5,features = VariableFeatures(data_5))
data_5<-RunPCA(data_5,features = VariableFeatures(data_5),npcs = 50)

##(CA-primary,LN-metastasis)
data_5$group<-NA
data_5$sampleID<-NA
for (i in 1:ncol(data_5)){
  list<-strsplit(rownames(data_5@meta.data)[i],split = "_")
  sample<-sapply(list,"[",1)
  tissue<-substr(sample,1,2)
  data_5$group[i]<-ifelse(tissue=="CA","primary","metastasis")
  data_5$sampleID[i]<-sample
}

data_5$orig.ident<-"GSE167036" 
save(data_5,file="GSE167036_PCA_PM.RData")

#GSE176078 
dir="./GSE176078/"
data<-Read10X(data.dir = dir,
              gene.column =1)
sce<-CreateSeuratObject(counts = data,
                        project="GSE176078") 
dim(sce)

data_6<-NormalizeData(sce,normalization.method = "LogNormalize",
                      scale.factor = 10000)
data_6<-FindVariableFeatures(data_6)
data_6<-ScaleData(data_6,features = VariableFeatures(data_6))
data_6<-RunPCA(data_6,features = VariableFeatures(data_6),npcs = 50)


data_6$group<-"primary"
data_6$orig.ident<-"GSE176078"
data_6$sampleID<-NA
for (i in 1:ncol(data_6)){
  list<-strsplit(rownames(data_6@meta.data)[i],
                 split = "_")
  data_6$sampleID[i]<-sapply(list,"[",1)
  print(i)
}
save(data_6,file="GSE176078_PCA_PM.RData") 

setwd("./")
datasets<-list.files()
for (i in 1:6){
  load(datasets[i])
}

##GSE225600(data_1)
data_1_p<-subset(data_1,subset = (group=="primary"))
data_1_m<-subset(data_1,subset = (group=="metastasis"))
##GSE188807(data_2)
data_2_m<-subset(data_2,subset = (group=="metastasis"))
##GSE195861(data_3)
data_3_p<-subset(data_3,subset = (group=="primary"))
data_3_m<-subset(data_3,subset = (group=="metastasis"))
##GSE161529(data_4)
data_4_p<-subset(data_4,subset = (group=="primary"))
data_4_m<-subset(data_4,subset = (group=="metastasis"))
##GSE167036(data_5)
data_5_p<-subset(data_5,subset = (group=="primary"))
data_5_m<-subset(data_5,subset = (group=="metastasis"))
##GSE176078(data_6)
data_6_p<-data_6


##primary
scelist_p<-list(data_1_p,data_3_p,data_4_p,
                data_5_p,data_6_p)
save(scelist_p,file="sc_primary.RData")
##metastasis
scelist_m<-list(data_1_m,data_2_m,data_3_m,data_4_m,
                data_5_m)
save(scelist_m,file="sc_metastasis.RData")

############### Batch effect removal (harmony) ################
library(harmony)

###merge data
load("./sc_primary.RData")

setwd("./")
sce <- append(scelist_m,scelist_p)
sce.merge <- sce[[1]]
sce.all <- merge(sce.merge,y=unlist(sce[2:length(sce)]))

save(sce.merge,file="sce_p+m.RData")

library(harmony)
library(Seurat)
library(future)

availableCores() 
plan("multicore", workers = 8)
options(future.globals.maxSize = 3000 * 1024^2)


sce_1<-NormalizeData(sce.all,
                     normalization.method = "LogNormalize",
                     scale.factor = 10000)
sce_1<-FindVariableFeatures(sce_1)

sce_1<-ScaleData(sce_1,
                 features = VariableFeatures(sce_1))
sce_1<-RunPCA(sce_1,
              features = VariableFeatures(sce_1),
              npcs = 50)


ElbowPlot(sce_1,ndims = 50) 
#dim=1:30

######PCA
sce_1<-IntegrateLayers(sce_1,
                       method = HarmonyIntegration,
                       orig.reduction="pca",
                       new.reduction="harmony",
                       verbose=T) 
sce_1@reductions$harmony

sce_1_1<-FindNeighbors(sce_1,
                       reduction = "harmony",
                       dims = 1:30,
                       k.param = 20)
library(ggplot2)
p1<-DimPlot(sce_1_1,
            reduction = "pca",
            shuffle = T,
            group.by = "orig.ident",
            raster=FALSE)+
  labs(title = "PCA before harmony integration")
p2<-DimPlot(sce_1_1,
            reduction = "harmony",shuffle = T,
            group.by = "orig.ident",
            raster=FALSE)+
  labs(title = "PCA after harmony integration")

p1+p2

sce_1_1<-FindClusters(sce_1_1,
                      resolution=seq(0.1,1.0,0.1))

##resolution
library(clustree)
clustree(sce_1_1@meta.data,
         prefix="RNA_snn_res.")+
  coord_flip()
#resoltion=0.6,n.cluster=33 

#UMAP
sce_1_1<-RunUMAP(sce_1_1,
                 reduction = "harmony", 
                 n.neighbors = 30L,#
                 min.dist = 0.3,#
                 dims = 1:30)

########## Celltype annotation ###########
### SingleR
library(SingleR)
library(celldex)
library(Seurat)

blueprint<-BlueprintEncodeData()
monacoimmune<-MonacoImmuneData()

###
sce_singleR<-sce_1_1@assays$RNA$scale.data
sce_1_1$seurat_clusters<-sce_1_1$RNA_snn_res.0.6

###
singleR_res<-SingleR(test=sce_singleR, 
                     clusters = sce_1_1$seurat_clusters,
                     ref=list(BP=blueprint,MI=monacoimmune), 
                     labels=list(blueprint$label.main,monacoimmune$label.main))


celltype<-data.frame(cluster=rownames(singleR_res),
                     celltype=singleR_res$labels,
                     stringsAsFactors = F)

celltype$celltype<-gsub("-"," ",celltype$celltype)
write.csv(celltype,file="singleR_annotation.csv",
          quote = F,row.names=F)

sce_1_1$celltype<-celltype$celltype[match(sce_1_1$seurat_clusters,
                                          celltype$cluster)]


### Canonical markers
library(dplyr)
library(igraph)

sce_combined<-JoinLayers(sce_1_1,assay = 'RNA')
DefaultAssay(sce_combined) <- "integrated"
Idents(sce_combined)<-sce_combined$seurat_clusters

all.markers<-FindAllMarkers(sce_combined,
                            only.pos = TRUE, 
                            logfc.threshold = 0.25,
                            min.pct = 0.1)
deg_markers<-all.markers %>% group_by(cluster) %>% top_n(n=3,wt=avg_log2FC)
write.csv(deg_markers,file = "cell_annotation_marker.csv",
          quote = F,row.names=F)
write.csv(all.markers,file = "cell_annotation_all_marker.csv",
          quote = F,row.names=F)

DotPlot(sce_combined,features=unique(deg_markers$gene))+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,size = 8,
                                   hjust = 1))+
  NoLegend()

###
DefaultAssay(sce_combined)<"RNA"
cell_marker<-read.csv("marker.csv",header=T,sep=",")

anno_marker<-list(B =c("MS4A1","CD19"),
                  CD4 =c("CD4","CD40LG","IL7R"),
                  CD8 =c("CD8A","CD8B"),
                  Dendritic =c("FCER1A","CD1C"),
                  Endothelial =c("PECAM1","VWF","CDH5"),
                  Epithelial =c("EPCAM","CD24","MUC1"),
                  Fibroblasts =c("PDGFRB","COL1A1","DCN"),
                  Monocytes=c("FCGR3A","S100A9"),
                  Mast=c("TPSAB1","TPSB2","CPA3"),
                  Macrophages=c("CD163","LYZ"),
                  NK=c("NKG7","GNLY","KLRB1"),
                  Plasma=c("CD79A","JCHAIN"),
                  Pericytes=c("MCAM","ACTA2","COL1A2"),
                  T=c("CD3D","CD3E"))

###final annotation
final_anno<-read.csv("final anno.csv",header = T)
sce_combined$celltype_1<-final_anno$celltype[match(sce_combined$seurat_clusters,
                                                   final_anno$cluster)]


library(plot1cell)
library(Seurat) 
library(tidyverse)
library(stringr)
library(RColorBrewer)

for (i in 1:nrow(sce_combined@meta.data)){
  if (sce_combined$celltype_1[i] %in% c("EDC","Non EDC"))
    sce_combined$celltype_1[i]<-"Epithelial cells"
  print(i)
}

Idents(sce_combined)<-sce_combined$celltype_1

##data preparation
circlize_data<-prepare_circlize_data(sce_combined,scale=0.8)
##set colors
#cluster_colors<-rand_color(length(levels(sce_combined)))
celltype_colors<-c("#d51f46","#474e6a","#408a44","#89488f","#f47d4b",
                   "#feca00","#8a9fd1","#c06cab","#e6c4dc","#90d5e4")
group_colors<-c("#E1BD83","#499D8F")

plot_circlize(circlize_data,do.label = T, pt.size = 0.01,
              col.use = celltype_colors,
              bg.color = 'white', 
              kde4d.n = 1000,   
              repel = T,        
              label.cex = 1)
add_track(circlize_data,      
          group = "group",    
          colors = group_colors, 
          track_num = 4)
#plot group
col_group<-c("#E1BD83","#499D8F")
lgd_points <- Legend(labels = names(table(cc$group)), 
                     type = "points",                  
                     title_position = "topleft",       
                     title = "Group",                  
                     title_gp = gpar(col='black',
                                     fontsize = 7, 
                                     fontface='bold'),     
                     legend_gp = gpar(col = col_group),    
                     labels_gp = gpar(col='black',fontsize = 5),    
                     grid_height = unit(4, "mm"),                  
                     grid_width = unit(4, "mm"),                
                     background = col_group)
draw(lgd_points, 
     x = unit(15, "mm"), 
     y = unit(50, "mm"),
     just = c("right", "bottom"))


#### 
library(Seurat)
library(dplyr)
library(stringr)

table(sce_combined$celltype_1)
metadata_1<-FetchData(sce_combined,c("group","celltype_1"))

cell_count<-metadata_1 %>% count(group,celltype_1)

total_count<-cell_count %>% group_by(celltype_1) %>%
  summarise(total=sum(n))
cell_count<-cell_count %>% left_join(total_count,by="celltype_1")

cell_count<-cell_count %>% mutate(percentage= n/total*100)

pdf("celltype_percentage_1.pdf",width = 4,height = 5)
ggplot(cell_count,aes(celltype_1,percentage,fill=group))+  
  geom_bar(stat = "identity",position="fill",width = 0.8,size = 1,
           alpha=0.5)+
  scale_fill_manual(values = c("#E1BD83","#299D8F"))+
  scale_y_continuous(expand=c(0,0))+
  mytheme+
  labs(x="Celltype",y="Relative Abundance")+
  theme(axis.title=element_text(color="black",face="bold"),
        axis.text.x = element_text(color="black",angle = 45, hjust = 1),
        axis.text.y = element_text(color="black"),
        legend.position = "none")+
  coord_flip()
dev.off()

##
devtools::install_github("junjunlab/ClusterGVis")
library(ClusterGVis)

for (i in 1:nrow(sce_combined@meta.data)){
  print(i)
  if (sce_combined$celltype_1[i] %in% c("EDC","Non EDC"))
    sce_combined$celltype_1[i]<-"Epithelial cells"
}

Idents(sce_combined)<-"celltype_1"
markers<-FindAllMarkers(sce_combined,
                        logfc.threshold = 0.25, 
                        min.pct = 0.1, 
                        only.pos = TRUE)
top5 <- markers %>% group_by(cluster) %>% top_n(5,wt = avg_log2FC)
write.csv(top5,"S2 Top 5 markers of each cell type.csv",row.names = F)

###
library(clusterProfiler)
#devtools::install_github("junjunlab/ClusterGVis")
library(ClusterGVis)
library(org.Hs.eg.db)
head(top5)##top5 markers
# prepare data from seurat object
st.data <- prepareDataFromscRNA(object = sce_combined,
                                diffData = top5,
                                showAverage = TRUE)
enrich <- enrichCluster(object = st.data,
                        OrgDb = org.Hs.eg.db,
                        type = "BP",
                        organism = "hsa",
                        pvalueCutoff = 0.1,
                        topn = 5,
                        seed = 5201314)
# add gene name
markGenes = unique(top5$gene)[sample(1:length(unique(top5$gene)),50,
                                     replace = F)]

# line plot
visCluster(object = st.data,
           plot.type = "line")

pdf('ClusterGVis_top5_celltype_GO.pdf',height = 10,width = 20,onefile = F)
visCluster(object = st.data,
           plot.type = "both",
           column_names_rot = 50,
           show_row_dend = F,
           markGenes = markGenes,
           markGenes.side = "left",
           annoTerm.data = enrich,
           line.side = "left",
           cluster.order = c(1:10),
           go.col = rep(jjAnno::useMyCol("stallion",n = 10),each = 5),
           add.bar = T)
dev.off()



############PART2: sub_epi###################
library(Seurat)
library(harmony)

load("./sce_combined.RData")

sce<-subset(sce_combined,celltype_1=="Epithelial cells")

sce_epi<-CreateSeuratObject(counts = sce@assays$RNA$counts,
                            meta.data = sce@meta.data)
Idents(sce)<-sce$orig.ident

##2nd dimensional reduction
sce<-NormalizeData(sce_epi,
                   normalization.method = "LogNormalize",
                   scale.factor = 10000)
sce<-FindVariableFeatures(sce)
sce<-ScaleData(sce,features = VariableFeatures(sce))
sce<-RunPCA(sce,
            features = VariableFeatures(sce),
            npcs = 50)
ElbowPlot(sce,ndims = 30)

sce[["RNA"]] <- split(sce[["RNA"]], f = sce$orig.ident)
sce<-IntegrateLayers(sce,
                     method = HarmonyIntegration,
                     orig.reduction="pca",
                     new.reduction="harmony",
                     verbose=T) 

sce_1<-FindNeighbors(sce,
                     reduction = "harmony",
                     dims = 1:30)
sce_1<-FindClusters(sce_1,resolution = seq(0.1,0.5,0.1))
##resolution
library(clustree)
clustree(sce_1@meta.data,
         prefix="RNA_snn_res.")+
  coord_flip()

sce_1_1<-RunUMAP(sce_1,
                 reduction = "harmony", 
                 n.neighbors = 30L,#
                 min.dist = 0.3,#
                 dims = 1:30)

################### EMT score ###########################
library(imogimap)
test<-get_emt_score(pdf=expr)
summary(test)
test$EMT_group<-ifelse(test$EMTscore < mean(test$EMTscore),"low","high")
test$EMT_group<-as.factor(test$EMT_group)
write.csv(test,file = "EMT_score.csv",quote = F,row.names=F)

test<-test[order(test$EMTscore,decreasing = F),]
test$id<-c(1:length(test$EMTscore))

ggplot(test,aes(x=id,y=EMTscore)) +
  geom_point(aes(col = EMT_group)) +
  scale_colour_manual(values = c("#e99c93","#9facd3")) +
  geom_hline(yintercept = mean(test$EMTscore), 
             colour="grey", 
             linetype="dashed", 
             size=0.8) +
  geom_vline(xintercept = sum(test$EMT_group == "low"), 
             colour="grey", 
             linetype = "dashed", 
             size = 0.8) +
  mytheme

colnames(test)[1]<-"cell_sampleID"
metadata<-sce_1_1@meta.data
metadata$cell_sampleID<-rownames(metadata)
metadata<-merge(metadata,test,by="cell_sampleID")

metadata$seurat_clusters<-metadata$RNA_snn_res.0.1
colnames(metadata)[15]<-"Cluster"
metadata<-metadata[order(metadata$Cluster,decreasing = F),]

sce_1_1@meta.data<-metadata

ggplot(metadata,aes(x=Cluster,y=EMTscore,fill=Cluster))+
  geom_half_violin(aes(fill=Cluster),position=position_nudge(x=0.25),side="r",width=2.0,color=NA)+
  geom_boxplot(aes(fill=Cluster),width=0.3,size=0.5,outlier.color=NA,position=position_nudge(x=0))+
  theme_classic()+
  ylim(NA,0.8)+
  scale_fill_manual(values=colorlist)+
  mytheme+
  theme(legend.position="none")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.title = element_text(size=15,color="black"), 
        axis.text = element_text(size=15, color="black"),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

################ CNV score #####################
Sys.setenv(JAGS_HOME="E:/JAGS/")
library(Seurat)
library(rjags)
library(infercnv)
library(AnnoProbe)

#exp_file
##epi
load("./sce_epi.RData")

Idents(sce_1_1)<-paste0("C",Idents(sce_1_1))
table(Idents(sce_1_1))
sce_epi<-sce_1_1
sce_epi<-JoinLayers(sce_epi)
sce_epi$RNA_snn_res.0.1<-paste0("C",sce_epi$RNA_snn_res.0.1)

expr_epi<-as.data.frame(GetAssayData(sce_epi,
                                     layer = "count",
                                     assay = "RNA"))

##all
load("./sce_combined.RData")

sce_fib<-sce_combined[,sce_combined$celltype_1==c("Fibroblasts")]
fib<-rownames(sce_fib@meta.data)
fib_sample<-sample(fib,5000)
expr_fib<-as.data.frame(GetAssayData(subset(sce_fib,cells = fib_sample),
                                     layer="count",
                                     assay = "RNA"))

sce_endo<-sce_combined[,sce_combined$celltype_1==c("Endothelial cells")]
endo<-rownames(sce_endo@meta.data)
endo_sample<-sample(endo,5000)
expr_endo<-as.data.frame(GetAssayData(subset(sce_endo,cells = endo_sample),
                                      layer="count",
                                      assay = "RNA"))

spike_mat1<-expr_fib
spike_mat2<-expr_endo     
save(spike_mat1,spike_mat2,file="reference.RData")

table(rownames(expr_epi) %in% rownames(spike_mat1))
table(rownames(expr_epi) %in% rownames(spike_mat2))

identical(rownames(expr_epi),rownames(spike_mat1))

dat<-cbind(expr_epi,spike_mat1,spike_mat2)
length(colnames(dat)) 


#group_file
groupinfo<-data.frame(v1=colnames(dat_1),
                      v2=c(sce_epi$RNA_snn_res.0.1,
                           rep('spike-1',2000),
                           rep('ref-1',3000),
                           rep('spike-2',2000),
                           rep('ref-2',3000)))
table(groupinfo$v2)

write.table(groupinfo,file="infercnv_groupinfo.txt",
            quote = F,
            row.names = F,
            col.names=F,
            sep = "\t")

#gene_info
geneinfo<-annoGene(rownames(dat),"SYMBOL",'human')

geneinfo<-geneinfo[with(geneinfo,order(chr,start)),c(1,4:6)]
geneinfo<-geneinfo[!duplicated(geneinfo[,1]),]

head(geneinfo)
length(unique(geneinfo[,1])) 

dat_1<-dat[rownames(dat) %in% geneinfo$SYMBOL,]
dat_1<-dat_1[match(geneinfo$SYMBOL,rownames(dat_1)),]

write.table(dat_1,file="infercnv_expfile.txt",
            quote = F,
            row.names = T,
            sep = "\t")
write.table(geneinfo,file="infercnv_geneinfo.txt",
            quote = F,
            row.names = F,
            col.names = F,
            sep="\t")

cnv_obj<-CreateInfercnvObject(raw_counts_matrix = "infercnv_expfile.txt",
                              annotations_file = "infercnv_groupinfo.txt",
                              delim="\t",
                              gene_order_file = "infercnv_geneinfo.txt",
                              ref_group_names = c("ref-1",
                                                  "ref-2"))
cnv_obj2<-infercnv::run(cnv_obj,  
                        cutoff=0.1, # Smart-seq2 cutoff=1, and 10x Genomics cutoff=0.1
                        out_dir= "infercnv_output", # dir is auto-created for storing outputs
                        cluster_by_groups=T , #cluster 
                        hclust_method="ward.D2", 
                        plot_steps=T)          


cnv_obj<-readRDS("./infercnv_output/run.final.infercnv_obj")
expr<-cnv_obj@expr.data

tmp1<-expr[,cnv_obj@reference_grouped_cell_indices$`ref-1`]
tmp2<-expr[,cnv_obj@reference_grouped_cell_indices$`ref-2`]
tmp<-cbind(tmp1,tmp2)

down<-mean(rowMeans(tmp))-2*mean(apply(tmp,1,sd))
up<-mean(rowMeans(tmp))+2*mean(apply(tmp,1,sd))
oneCopy<-up-down

a1<-down-2*oneCopy
a2<-down-1*oneCopy
a3<-up+1*oneCopy
a4<-up+2*oneCopy

cnv_score_table<-expr
cnv_score_mat<-as.matrix(cnv_score_table)

#scoring
cnv_score_table[cnv_score_mat > 0 & cnv_score_mat < a2] <- "A" #complete loss. 2pts
cnv_score_table[cnv_score_mat >= a2 & cnv_score_mat < down] <- "B" #loss of one copy. 1pts
cnv_score_table[cnv_score_mat >= down & cnv_score_mat <  up ] <- "C" #Neutral. 0pts
cnv_score_table[cnv_score_mat >= up  & cnv_score_mat <= a3] <- "D" #addition of one copy. 1pts
cnv_score_table[cnv_score_mat > a3  & cnv_score_mat <= a4 ] <- "E" #addition of two copies. 2pts
cnv_score_table[cnv_score_mat > a4] <- "F" #addition of more than two copies. 2pts  

#replace with score
cnv_score_table_pts <- cnv_score_mat
rm(cnv_score_mat)
cnv_score_table_pts[cnv_score_table == "A"] <- 2
cnv_score_table_pts[cnv_score_table == "B"] <- 1
cnv_score_table_pts[cnv_score_table == "C"] <- 0
cnv_score_table_pts[cnv_score_table == "D"] <- 1
cnv_score_table_pts[cnv_score_table == "E"] <- 2
cnv_score_table_pts[cnv_score_table == "F"] <- 2

cell_score_cnv<-as.data.frame(colSums(cnv_score_table_pts))
colnames(cell_score_cnv)<-"cnv_score"
head(cell_score_cnv)

score<-cell_score_cnv


a<-groupinfo
a$V2<-gsub("ref-1|spike-1","Fib",a$V2)
a$V2<-gsub("ref-2|spike-2","Endo",a$V2)
table(a$V2)
table(groupinfo$V2)

identical(groupinfo$V1,rownames(score))

score$group<-a$V2
table(score$group)

library(ggthemes)
library(ggplot2)
library(gghalves)


ggplot(score,aes(x=group,y=cnv_score,fill=group))+
  geom_half_violin(aes(fill=group),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=group),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  theme_classic()+
  labs(x="", y="CNV Score")+
  theme(legend.position="none")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))


############## EDC tag  (6.9.17.21) ####################
for (i in 1:nrow(sce_1_1@meta.data)){
  if(sce_1_1$RNA_snn_res.0.1[i] %in% c("6","9","17","21"))
    sce_1_1$celltype_1[i]<-"EDC"
  else sce_1_1$celltype_1[i]<-"Non EDC"
}

################### Immune escape #####################
immune_gene<-read.csv("Table_S10_coreCTLgenes.csv")
immune_gene$GENE<-toupper(immune_gene$GENE)
immune_gene_list<-list(immune_gene$GENE)

expr<-sce_1_1@assays$RNA$counts
expr<-as.matrix(expr)
matrix<-gsva(expr=expr,
             gset.idx.list =immune_gene_list,
             kcdf="Poisson",
             method="ssgsea",
             abs.ranking=T,
             parallel.sz=3)

sce_1_1$immune_escape_score<-matrix[1,]
metadata_1<-sce_1_1@meta.data

###################### CytoTRACE ###########################
library(CytoTRACE)

sce_1_1<-JoinLayers(sce_1_1)
expr<-sce_1_1@assays$RNA$counts
expr<-as.matrix(expr)

res<-CytoTRACE(mat=expr)

expression_data <- GetAssayData(sce_1_1,layer = "counts")

annotation <- data.frame(phenotype = sce_1_1@meta.data$celltype_1) %>% 
  set_rownames(., colnames(sce_1_1))

umap_raw <- as.data.frame(sce_1_1@reductions$umap@cell.embeddings)

plotCytoGenes(res,
              numOfGenes=10)
plotCytoTRACE(res,
              emb = umap_raw,
              phenotype=sce_1_1$celltype_1,
              gene="Top4a",
              colors = c("#D3A4C3","#7F9FD1"))

####################### Hallmark correlation  ##########################
library(Seurat)
library(mascarade)
library(tidyverse)
library(data.table)
library(qs)
library(ggridges)
library(reshape2)

hallmark_index<-c(1,2,12,17,19,22,36)
matrix_1<-matrix[hallmark_index,]
dt<-as.data.frame(t(matrix_1))

group<-metadata_1[,c("cell_sampleID","celltype_1")]
dt$cell_sampleID<-rownames(dt)
dt<-merge(dt,group,by="cell_sampleID")

ggplot(dt, aes(x = HYPOXIA, y = celltype_1, fill = celltype_1)) +
  geom_density_ridges(quantile_lines = TRUE, quantiles = 2) +
  scale_fill_manual(values = c("#D3A2C3","#7F9FD1")) +
  ggtitle("") +
  theme_test()

rownames(dt)<-dt$cell_sampleID

cytotrace_score<-read.table("edc_cytotrace_score.txt",header = T)
immune_score<-read.table("edc_immune_score.txt",header=T)
immune_score$sampleID<-rownames(immune_score)
df<-merge(immune_score,dt,by="sampleID")
df<-merge(cytotrace_score,df,by="sampleID")
rownames(df)<-df$sampleID

df_1<-df[,-c(1,11)]

df_rcorr <- corr.test(as.matrix(df_1), method = "pearson")
r <- as.data.frame(df_rcorr$r)  
p <- as.data.frame(df_rcorr$p)  

r$score<-rownames(r)
p$score<-rownames(p)

r <- melt(r, id = 'score')
p <- melt(p, id = 'score')
pearson <- cbind(r, p$value)
colnames(pearson) <- c('hallmark', 'score', 'pearson_correlation', 'p.value')
pearson$score <- factor(pearson$score, levels = colnames(df_1))
head(pearson)

ggplot() +
  geom_tile(data = pearson, aes(x = hallmark, y = score, fill = pearson_correlation)) +
  scale_fill_gradientn(colors = c("#e2b7d6","#ffffff","#7ec2b7"), 
                       limit = c(-1, 1))+
  coord_polar()+ #**
  theme_bw()+
  theme(panel.border = element_blank(),  # 隐藏图形的边框
        panel.grid = element_blank(),   # 隐藏背景网格线
        axis.title = element_blank()) + # 隐藏轴标题
  scale_y_discrete(expand=expansion(mult=c(1,0)))+
  scale_x_discrete(expand=expansion(mult=c(0.2,0)))




pdf("cor.pdf",width=20,height = 20)
corrplot(r,method = "square", #热图样式："circle","square","ellipse","number","shade","color","pie         
         type = "upper", #绘制上三角热图（包含对角线）        
         tl.pos = "lt", #标签在左侧和顶部显示。"ld"在左侧和底部显示，"d"仅在对角线显示。  
         tl.srt = 25, #上方标签旋转角度       
         tl.col = "black", #标签颜色为黑色      
         tl.cex = 2, #调整文字标签大小        
         tl.offset = 0.5, #调整文字与边线距离   
         cl.pos = "r", #图例位于右侧。"b"在下方，"n"不显示图例。      
         cl.length = 5, cl.cex = 2, #图例色块数量和字体大小    
         cl.ratio = 0.2, cl.offset = 0.5, #图例宽度及偏移边线距离       
         #p.mat = p, #显著性p值数据集      
         #sig.level = c(0.001,0.01,0.05), #设置显著性标注水平      
         #insig = "label_sig", #显著性标注为星号。显著性标注样式："pch", "p-value", "blank", "n", "label_sig"   
         addgrid.col=NA,
         col = colorRampPalette(c("#e2b7d6","#ffffff","#7ec2b7"))(30), #选择热图颜色并设置50个过渡色  
         pch.cex = 2, #显著性标注大小      
         pch.col = "black") #显著性标注颜色
dev.off()



df_edc<-df[which(df$celltype_1=="EDC"),]

p1<-ggplot(df_edc,aes(x=HYPOXIA,y=immune_score))+
  geom_point(color="grey",size=0.5)+
  geom_smooth(aes(color=celltype_1),
              method = lm ,
              se=F,fullrange=TRUE)+
  geom_rug(aes(color=celltype_1))+
  scale_color_manual(values=c("#d78b99", "#88beaa","#f9e17a"))+
  scale_fill_manual(values=c("#d78b99", "#88beaa","#f9e17a"))+
  stat_cor(aes(color=celltype_1),
           method="pearson")+
  mytheme+
  labs(x="Hallmark_HYPOXIA",
       y="Immune Escape")+
  theme(legend.position = "none",
        axis.title = element_text(color = "black",
                                  face="bold",
                                  size = 15),
        axis.text= element_text(color = "black",
                                size=15))

p2<-ggplot(df_edc,aes(x=GLYCOLYSIS,y=immune_score))+
  geom_point(color="grey",size=0.5)+
  geom_smooth(aes(color=celltype_1),
              method = lm ,
              se=F,fullrange=TRUE)+
  geom_rug(aes(color=celltype_1))+
  scale_color_manual(values=c("#88beaa","#f9e17a"))+
  scale_fill_manual(values=c("#88beaa","#f9e17a"))+
  stat_cor(aes(color=celltype_1),
           method="pearson")+
  mytheme+
  labs(x="Hallmark_GLYCOLYSIS",
       y="Immune Escape")+
  theme(legend.position = "none",
        axis.title = element_text(color = "black",
                                  face="bold",
                                  size = 15),
        axis.text= element_text(color = "black",
                                size=15))
p3<-ggplot(df_edc,aes(x=cytotrace_score,y=immune_score))+
  geom_point(color="grey",size=0.5)+
  geom_smooth(aes(color=celltype_1),
              method = lm ,
              se=F,fullrange=TRUE)+
  geom_rug(aes(color=celltype_1))+
  scale_color_manual(values=c("#f9e17a"))+
  scale_fill_manual(values=c("#f9e17a"))+
  stat_cor(aes(color=celltype_1),
           method="pearson")+
  mytheme+
  labs(x="CytoTRACE score",
       y="Immune Escape")+
  theme(legend.position = "none",
        axis.title = element_text(color = "black",
                                  face="bold",
                                  size = 15),
        axis.text= element_text(color = "black",
                                size=15))
p1+p2+p3

################## DEGs (EDC/Non EDC)  ####################
library(Seurat)
library(MAST)
library(tidyverse)

edc_deg<-FindMarkers(sce_1_1,
                     test.use="MAST",
                     logfc.threshold = 0.25,
                     min.pct = 0.1,
                     ident.1= "EDC",
                     group.by = sce_1_1$celltype_1) 
write.csv(edc_deg,file="edc_marker_mast_raw.csv")

edc_deg_1<-edc_deg[which((edc_deg$p_val_adj<0.05) & abs(edc_deg$avg_log2FC)>1.0),]
edc_deg_1$g<-ifelse(edc_deg_1$avg_log2FC>0,"UP","DOWN")
table(edc_deg_1$g)
write.csv(edc_deg_1,file="edc_marker.csv")

p<-0.05
log2fc<-1.0

edc_deg$group<-as.factor(
  ifelse(edc_deg$p_val_adj<0.05 & abs(edc_deg$avg_log2FC)>1.0,
         ifelse(edc_deg$avg_log2FC>1.0,"UP","DOWN"),"NOT"))

###enrichGO
library(clusterProfiler)
library(org.Hs.eg.db)

genename<-rownames(edc_deg_1)

gene_map <- select(org.Hs.eg.db, keys=genename, 
                   keytype="SYMBOL", columns=c("ENTREZID"))
head(gene_map)
write.csv(gene_map,file="edc_deg_id.csv",
          quote = F,row.names=F) 

edc_deg$gene<-rownames(edc_deg)
data<-merge(edc_deg,gene_map,by.x="gene",by.y="SYMBOL")
gcSample<-split(data$ENTREZID,data$g)

ego<-compareCluster(gcSample,
                    fun="enrichGO",
                    OrgDb="org.Hs.eg.db",
                    ont="BP",
                    pvalueCutoff=0.05,
                    qvalueCutoff=0.05)
dt<-ego@compareClusterResult
dt_up<-subset(dt,subset=(dt$Cluster=="UP"))

p2<-ggplot(dt_up,aes(x=Count,y=Description))+
  geom_col(width = 0.1, 
           fill= 'grey') +
  geom_point(aes(color = Description), size = 5)+
  theme_bw()+
  theme(axis.text.y = element_blank()) +
  scale_color_manual(values = colorlist) +
  labs(x = 'Count of genes', y = '', title = '') +
  theme(legend.position = 'none',
        plot.title = element_text(hjust = 0.5, face = 'bold'),
        panel.grid = element_blank(),
        axis.title = element_text(size = 12,color="black",face = "bold"),
        axis.text = element_text(size = 12,color = "black"))

p1<-ggplot()+
  geom_bar(data=dt_up,
           aes(x=log10(pvalue_loc),y=Description,fill = Description),
           width= 0.5, 
           stat= 'identity')+
  theme_bw()+
  theme(axis.text.y = element_blank()) + #去掉y轴标签
  geom_text(data = dt_up,
            aes(x = 0, #用数值向量控制文本标签起始位置
                y= Description,
                label= Description),
            size= 2,
            hjust= 0)+ #左对齐
  scale_fill_manual(values = colorlist) +
  labs(x="log10(adj.P.Val)",y = '', title = '') +
  theme(legend.position = 'none',
        plot.title = element_text(hjust = 0.5, face = 'bold'),
        panel.grid = element_blank(),
        axis.ticks.y=element_blank(),
        axis.title = element_text(size = 12,color="black",face = "bold"),
        axis.text = element_text(size = 12,color = "black"))

p1+p2

################# Pseudotime:Slingshot #######################
library(slingshot)
library(BUSpaRse)
library(tidyverse)
library(tidymodels)
library(Seurat)
library(scales)
library(viridis)
library(tradeSeq)

library(SingleCellExperiment)
library(RColorBrewer)

load("./sub_epi.RData")
sce_1<-GetAssayData(sce_1_1,assay = "RNA")
sce_1<-AddMetaData(sce_1_1,metadata = sce_1_1@meta.data)

sce_epi<-as.SingleCellExperiment(sce_1)

res<-slingshot(sce_epi,
               clusterLabels ="RNA_snn_res.0.1",
               reducedDim = 'UMAP',       
               start.clus ="Non EDC",
               reweight = FALSE)

#设置颜色
cell_pal <- function(cell_vars, pal_fun,...) {  
  if (is.numeric(cell_vars)) {    
    pal <- pal_fun(100, ...)   
    return(pal[cut(cell_vars, breaks = 100)])  
  } 
  else {    
    categories <- sort(unique(cell_vars))    
    pal <- setNames(pal_fun(length(categories), ...), 
                    categories)    
    return(pal[cell_vars])  }}
cell_colors <- cell_pal(sce_epi$celltype_1, hue_pal())#, brewer_pal("qual", "Set4")

plot(reducedDims(res)$UMAP,
     pch = 16, cex = 0.5)
lines(SlingshotDataSet(res),lwd=4,col=brewer.pal(9,"Set1"))

colors<-colorRampPalette(brewer.pal(11,'Spectral')[-6])(100)
plotcol<-colors[cut(res$slingPseudotime_1,breaks=100)]
plotcol[is.na(plotcol)]<-"lightgrey"

pdf("slingPseudotime_14.pdf",width = 10,height = 10)
plot(reducedDims(res)$UMAP, 
     col = plotcol, 
     pch = 16, cex = 0.5)
lines(SlingshotDataSet(res), 
      lwd=4, 
      col=brewer.pal(9,"Set1"))
dev.off()

##lineage 5
coldata <- colData(res)
coldata <- data.frame(celltype = coldata@listData$celltype_1, 
                      sampleId = coldata@listData$sampleID,
                      plotcol = plotcol)
rownames(coldata) <- res@colData@rownames

# filter for lineage 5
#1. cell barcodes
filter_cell<-dplyr::filter(coldata,plotcol != "lightgrey")
filter_cell <- rownames(filter_cell)
head(filter_cell)

#4. expr
counts <- res@assays@data@listData$counts
filter_counts <- counts[,filter_cell]
filter_counts[1:5,1:5]

# sample 4000-3000 cells
set.seed(0101)
scell <- sample(colnames(filter_counts), size = 3000)

filter_counts <- filter_counts[, scell]
dim(filter_counts)

# convert to SingleCellExperiment object
filter_sim <- SingleCellExperiment(assays = List(counts = filter_counts))

# colData
filter_coldata <- colData(res)[scell, 1:3] #提取metadata前3列
filter_sim@colData <- filter_coldata

# reduction
rd <- reducedDim(res,"UMAP")
filter_rd <- rd[scell,]
reducedDims(filter_sim) <- SimpleList(UMAP = filter_rd)

##由于重新构建对象，需要重新分析轨迹
##使用k-means方法更换细胞分类信息
# K-Means
set.seed(0101)
cl <- kmeans(filter_rd, centers = 4)$cluster # 
head(cl)
colData(filter_sim)$kmeans <- cl

## 可视化聚类分群的结果
library(RColorBrewer)
mycolors <- brewer.pal(4,"Set1") # colors

plt_k <- data.frame(filter_rd,
                    kmeans_clusters = factor(cl, 
                                             levels = sort(unique(cl))))
ggplot(plt_k, aes(umap_1, umap_2))+
  geom_point(aes(color = kmeans_clusters), size = 0.5)+
  scale_color_manual(values = mycolors)+
  theme_bw()+
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank())+
  xlab('UMAP_1')+
  ylab('UMAP_2')+
  guides(color = guide_legend(override.aes = list(size = 5)) # 调整图例展示的点大小
  )  


filter_sim_5 <- slingshot(filter_sim,
                          clusterLabels = 'kmeans',
                          reducedDim = 'UMAP',
                          start.clus= "1", #
                          end.clus = "3" #
)
head(colnames(colData(filter_sim_5)))

plot(reducedDims(filter_sim_5)$UMAP, pch=16, cex=0.5)
lines(SlingshotDataSet(filter_sim_5), lwd=4, col="red")

#
#tradeSeq Fit negative binomial model 拟合
library(tradeSeq)

# 
counts <- filter_sim_5@assays@data$counts
crv <- SlingshotDataSet(filter_sim_5)

counts<-counts[rownames(counts) %in% edc_deg$X,]

set.seed(0101)
icMat <- evaluateK(counts = counts, 
                   sds = crv, 
                   k = 3:10,    # no more than 14
                   nGenes = 500, # 
                   verbose = T)

#nknots = 6
#GBM
set.seed(0101)
pseudotime <- slingPseudotime(crv, na = FALSE)
cellWeights <- slingCurveWeights(crv)

BPPARAM <- BiocParallel::bpparam()
BPPARAM$workers <- 10


sce <- fitGAM(counts = counts, 
              pseudotime = pseudotime, 
              cellWeights = cellWeights,
              nknots = 6, 
              verbose = T,
              parallel=TRUE, 
              BPPARAM = BPPARAM)

table(rowData(sce)$tradeSeq$converged) #检查基因收敛性


assoRes <- associationTest(sce)
head(assoRes)
## wald, df, pvalue, meanlogFC

assoRes_sig<-assoRes[which(assoRes$pvalue<0.05 & abs(assoRes$meanLogFC) >=1 ),]
assoRes_sig<-assoRes_sig[order(assoRes_sig$waldStat,decreasing = T),]

###test
sigGeneasso <- rownames(assoRes_sig)[1]
plotSmoothers(sce, counts, gene = sigGeneasso)

plotGeneCount(crv, counts, gene = sigGeneasso)

#
# 取出sce中的3000个细胞对应的细胞分型和配色信息
filter_coldata <- coldata[colnames(sce),]

# add pseudotime information
filter_coldata$Pseudotime <- sce$crv$pseudotime.Lineage1

# top6 genes
top6 <- rownames(assoRes_sig)[1:6]
top6_exp <- sce@assays@data$counts[top6,] 
top6_exp <- log4(top6_exp + 1) %>% t()

#
plt_data <- cbind(filter_coldata, top6_exp)

library(ggplot2)
library(ggsci)
library(ggpubr)
library(RColorBrewer)

plt_list <- list()
for (gene in top6) {
  print(gene)
  p <- ggscatter(data = plt_data,
                 x = 'Pseudotime',
                 y = gene,
                 color = 'celltype',
                 size = 0.6)+
    geom_smooth(se = F, color = '#EE8735')+
    theme_bw()+
    scale_color_manual(values=c("#D3A4C3","#7F9FD1"))+
    theme(legend.position = 'none',
          axis.text = element_text(size = 10),
          axis.title.x = element_text(size = 14,color="black",face="bold"),
          axis.title.y = element_text(size = 14,color="black",face="bold"))
  plt_list[[gene]] <- p
}

library(patchwork)
wrap_plots(plt_list)
ggsave(filename = 'slingshot_top6_assoResgenes.pdf', width = 9, height = 5)

write.csv(assoRes_sig,"assoRes_sig_lineage5.csv",row.names = T)

# Discovering progenitor marker genes 
startRes <- startVsEndTest(sce)
head(startRes)

# 
oStart <- order(startRes$waldStat, decreasing = TRUE)

# 
sigGeneStart <- names(sce)[oStart[1]]
plotSmoothers(sce, counts, gene = sigGeneStart)

plotGeneCount(crv, counts, gene = sigGeneStart)

##heatmap
slingshot_for_plotMatrix <- function(sce, #singlecellexperiment object
                                     filter_coldata, #pseudotime
                                     assoRes_sig, # genes associated with pseudotime
                                     n_bins,#merge similar intervals
                                     min_exp){
  filter_coldata<-filter_coldata[order(filter_coldata$Pseudotime),]
  pl_cells <- as.character(rownames(filter_coldata))
  
  pltmatrix<-sce@assays@data$logcounts
  pltmatrix<-pltmatrix[rownames(pltmatrix) %in% rownames(assoRes_sig),]
  #oeder the cells according to the value of pseudotime
  pltmatrix<-pltmatrix[,order(match(colnames(pltmatrix),pl_cells))]
  
  clust_expr_mat<-matrix(nrow = nrow(pltmatrix),
                         ncol = n_bins,
                         dimnames = list(rownames(pltmatrix),
                                         1:n_bins))
  
  max_pseudotime<-max(filter_coldata$Pseudotime)
  pseudotime_bin_size<-max_pseudotime/n_bins
  
  pseudotime_cluster_stat <- NULL
  filter_coldata$Pseudotime_bin <- NA_integer_
  
  for (i in 1:n_bins){
    bin_cells<-rownames(filter_coldata)[(filter_coldata$Pseudotime > (i-1)*pseudotime_bin_size) &
                                          (filter_coldata$Pseudotime <= i*pseudotime_bin_size)]
    filter_coldata$Pseudotime_bin[rownames(filter_coldata) %in% bin_cells]<-i
    #计算基因平均表达量
    m2 <- pltmatrix[,colnames(pltmatrix) %in% bin_cells]
    clust_expr_mat[,i] <- apply(m2, 1, mean, na.rm = TRUE)
  }  
  #数据缩放，为了更好的展现热图，并删除低表达基因
  mm1 <- clust_expr_mat - apply(clust_expr_mat, 1, mean, na.rm = TRUE)
  mm2 <- mm1[apply(abs(mm1),1, max, na.rm = TRUE) > min_exp,]
  
  return(mm2)
}

mm2 <- slingshot_for_plotMatrix(sce, 
                                filter_coldata,
                                assoRes_sig,
                                n_bins = 20, min_exp = 0.2)
max_range <- max(range(is.finite(mm2)))
lim <- c(-max_range, max_range)

library(pheatmap)

annotation_row <- data.frame(Cluster=factor(cutree(heatmap1$tree_row, 5)))
row.names(annotation_row) <- rownames(mm2)


rowcolor <- c("#e5a79a", "#eab67a","#d0d08a","#7da292","#6e8fb2")
names(rowcolor) <- c("1","2","3","2","5") #类型颜色

ann_colors <- list(pseudotime=viridis(100),
                   Cluster=rowcolor) #颜色设置

pheatmap(mm2,
         useRaster = T,
         cluster_cols=F,
         cluster_rows=T,
         show_rownames=F,
         show_colnames=F,
         clustering_method = "ward.D2",
         clustering_distance_rows = "euclidean",
         cutree_rows=5,
         border_color = NA,
         filename=NA,
         color = mako(100),
         breaks = seq(lim[1], lim[2], length.out = 100),
         annotation_colors=ann_colors,
         annotation_row = annotation_row
)
dev.off()

tree_module <- cutree(heatmap1$tree_row, k=5)
tree_module <- tibble(gene = names(tree_module), module = as.character(tree_module))
tree_module <- tree_module[heatmap1$tree_row$order,]

#cluster 1
cluster_1<-subset(tree_module,subset=(tree_module$module=="1"))
gene_map_1 <- select(org.Hs.eg.db, keys=cluster_1$gene, 
                     keytype="SYMBOL", columns=c("ENTREZID"))
head(gene_map_1)

ego_1<- enrichGO(OrgDb="org.Hs.eg.db", 
                 gene = gene_map_1$ENTREZID, 
                 ont = "BP", 
                 pvalueCutoff = 0.05, 
                 qvalueCutoff = 0.05,
                 readable= TRUE) 
#cluster 2
cluster_2<-subset(tree_module,subset=(tree_module$module=="2"))
gene_map_2 <- select(org.Hs.eg.db, keys=cluster_2$gene, 
                     keytype="SYMBOL", columns=c("ENTREZID"))

ego_2<- enrichGO(OrgDb="org.Hs.eg.db", 
                 gene = gene_map_2$ENTREZID, 
                 ont = "BP", 
                 pvalueCutoff = 0.05, 
                 qvalueCutoff = 0.05,
                 readable= TRUE) 

#cluster 3
cluster_3<-subset(tree_module,subset=(tree_module$module=="3"))
gene_map_3 <- select(org.Hs.eg.db, keys=cluster_3$gene, 
                     keytype="SYMBOL", columns=c("ENTREZID"))

ego_3<- enrichGO(OrgDb="org.Hs.eg.db", 
                 gene = gene_map_3$ENTREZID, 
                 ont = "BP", 
                 pvalueCutoff = 0.05, 
                 qvalueCutoff = 0.05,
                 readable= TRUE) 

#cluster 4
cluster_4<-subset(tree_module,subset=(tree_module$module=="4"))
gene_map_4 <- select(org.Hs.eg.db, keys=cluster_4$gene, 
                     keytype="SYMBOL", columns=c("ENTREZID"))

ego42<- enrichGO(OrgDb="org.Hs.eg.db", 
                 gene = gene_map_4$ENTREZID, 
                 ont = "BP", 
                 pvalueCutoff = 0.05, 
                 qvalueCutoff = 0.05,
                 readable= TRUE) 

#cluster 5
cluster_5<-subset(tree_module,subset=(tree_module$module=="5"))
gene_map_5 <- select(org.Hs.eg.db, keys=cluster_5$gene, 
                     keytype="SYMBOL", columns=c("ENTREZID"))

ego_5<- enrichGO(OrgDb="org.Hs.eg.db", 
                 gene = gene_map_5$ENTREZID, 
                 ont = "BP", 
                 pvalueCutoff = 0.05, 
                 qvalueCutoff = 0.05,
                 readable= TRUE) 

go_res_1<-ego_1@result
go_res_1<-go_res_1[order(go_res_1$Count,decreasing = T),]
go_res_1<-go_res_1[1:3,]
go_res_1$cluster<-rep("1",nrow(go_res_1))

go_res_2<-ego_2@result
go_res_2<-go_res_2[order(go_res_2$Count,decreasing = T),]
go_res_2<-go_res_2[1:3,]
go_res_2$cluster<-rep("2",nrow(go_res_2))

go_res_3<-ego_3@result
go_res_3<-go_res_3[order(go_res_3$Count,decreasing = T),]
go_res_3<-go_res_3[1:3,]
go_res_3$cluster<-rep("3",nrow(go_res_3))

go_res_4<-ego_4@result
go_res_4<-go_res_4[order(go_res_4$Count,decreasing = T),]
go_res_4<-go_res_4[1:3,]
go_res_4$cluster<-rep("4",nrow(go_res_4))

go_res_5<-ego_5@result
go_res_5<-go_res_5[order(go_res_5$Count,decreasing = T),]
go_res_5<-go_res_5[1:3,]
go_res_5$cluster<-rep("5",nrow(go_res_5))

go_res<-rbind(go_res_1,go_res_2,go_res_3,go_res_4,go_res_5)
write.csv(go_res,file="lineage_5_pseudotiime_pheatmap_enrichgo.csv",quote = F)

go_res_top3<-go_res %>% group_by(cluster) %>%
  top_n(3,wt=Count)
go_res_top3$cluster<-factor(go_res_top3$cluster,
                            levels = c("1","5","2","3","4"),
                            ordered = T)
go_res_top3$Description<-factor(go_res_top3$Description,
                                levels = rev(unique(go_res_top3$Description)),
                                ordered = T)

################## PART3: Cell-cell communication ##########################
levels(sce_combined)
new_cluster_id<-paste0("C",levels(sce_combined))
names(new_cluster_id)<-levels(sce_combined)
sce_combined<-RenameIdents(sce_combined,new_cluster_id)

colnames(sce_combined@meta.data)[6]<-"samples"

#分为P和M
sce_p<-subset(sce_combined,group=="primary")
sce_m<-subset(sce_combined,group=="metastasis")


library(CellChat)
library(tidyverse)
library(NMF)
library(ggalluvial)
library(patchwork)


cellchat_p<-createCellChat(sce_p@assays$RNA$data,
                           meta = sce_p@meta.data,
                           group.by = "celltype_1")
cellchat_m<-createCellChat(sce_m@assays$RNA$data,
                           meta = sce_m@meta.data,
                           group.by = "celltype_1")

save(cellchat_p,cellchat_m,file="1-8 cellchat_pm.rda")
rm(list=ls())
options(stringAsFactors=F)

#####################################
##使用人类L-R数据库
db.use<-subsetDB(CellChatDB.human,
                 search = "Secreted Signaling")

cellchat_1<-cellchat_m#
cellchat_1@DB<-db.use

##add data.signaling (797x360389)
cellchat_1<-subsetData(cellchat_1)

#future::plan("multiprocess",workers=1)

## analyse cell-cell communication of cellchat_m 
#and cellchat_p perspectively

###identify overexpressed genes
cellchat_1<-identifyOverExpressedGenes(cellchat_1,
                                       do.fast = FALSE)
##identify overexpressed L-Rs 
cellchat_1<-identifyOverExpressedInteractions(cellchat_1)

cellchat_1<-smoothData(cellchat_1,
                       adj=PPI.human)   

################ Deduce interactions according to expression matrix #########################
#prob, pval
cellchat_1<-computeCommunProb(cellchat_1,
                              raw.use=F, #使用smoothData产生的数据
                              population.size=T) #考虑每个细胞群中细胞比例的影响 
cellchat_1<-filterCommunication(cellchat_1,
                                min.cells=10)
net<-subsetCommunication(cellchat_1,
                         thresh = 0.05) ##所有互作计算结果
write.csv(net, file="m_cell communication L-R.csv")

net1<-subsetCommunication(cellchat_1,slot.name = "netP")
write.csv(net1, file="m_cell communication pathways.csv")

levels(cellchat_1@idents)##11种细胞类型

#net2<-subsetCommunication(cellchat_1,signaling = "TGFb")

##计算每个信号通路相关的所有L-R相互作用结果
#add netP: pathways, prob
cellchat_1<-computeCommunProbPathway(cellchat_1,
                                     thresh = 0.05)
write.table(cellchat_1@netP$pathways,file = "m_significant pathways.txt",
            row.names = F,sep = "",quote = F)
##计算整合的细胞类型之间的通信结果(count and weight)
cellchat_1<-aggregateNet(cellchat_1,
                         thresh = 0.05)#
##signaling Role(sender, receiver, mediator, influencer)
cellchat_1<-netAnalysis_computeCentrality(cellchat_1,
                                          thresh = 0.05)
cellchat_m<-cellchat_1
save(cellchat_m,file="cellchat_m.RData")


chat_list<-list(Primary=cellchat_p,Metastasis=cellchat_m)
cellchat_1<-mergeCellChat(chat_list,add.names=names(chat_list),
                          cell.prefix=T)
save(cellchat_1,file="merged cellchat.RData")

###################### Visualization #############################
library(ggsci)
## Number and Strength (Total)
p1<-compareInteractions(cellchat_1,show.legend = F,
                        color.use = c("#008B8B","#DEB887"),
                        group = c(1,2),measure = "count")
p2<-compareInteractions(cellchat_1,show.legend = F,
                        color.use = c("#008B8B","#DEB887"),
                        group = c(1,2),measure = "weight")
p1+p2
## Number and Strength (Celltype)
p1<-netVisual_heatmap(cellchat_1,
                      color.heatmap  = c("#008B8B","#DEB887"),
                      measure = "count")
p2<-netVisual_heatmap(cellchat_1,
                      color.heatmap  = c("#008B8B","#DEB887"),
                      measure = "weight")
p1+p2
## Network (Celltypes interested above)
cell<-c("B cells","CD4+ T cells","EDC","Non EDC",
        "Macrophages","Endothelial cells")
count_p<-cellchat_1@net$Primary$count[cell,cell]
count_m<-cellchat_1@net$Metastasis$count[cell,cell]

weight.max<-max(max(count_p),max(count_m))

par(mfrow=c(1,2))
netVisual_circle(count_p,weight.scale = T,
                 label.edge = T,
                 edge.weight.max = weight.max,
                 edge.width.max = 12,
                 shape = "csquare",
                 title.name = "Number of interactions of Primary")
netVisual_circle(count_m,weight.scale = T,
                 label.edge = T,
                 edge.weight.max = weight.max,
                 edge.width.max = 12,
                 shape = "csquare",
                 title.name = "Number of interactions of Metastasis")

par(mfrow=c(1,2))
netVisual_diffInteraction(cellchat_1,
                          comparison = c(1,2),
                          measure = "count",
                          sources.use = c(1,2,3,4,6,8),
                          targets.use = c(1,2,3,4,6,8),
                          color.edge = c('#F68282',"#25aff5"),
                          remove.isolate = T,
                          weight.scale = T,label.edge = F,
                          title.name = "Number of interactions")
netVisual_diffInteraction(cellchat_1,
                          comparison = c(1,2),
                          measure = "weight",
                          sources.use = c(1,2,3,4,6,8),
                          targets.use = c(1,2,3,4,6,8),
                          color.edge = c('#F68282',"#25aff5"),
                          remove.isolate = T,
                          weight.scale = T,label.edge = F,
                          title.name = "Strength of interactions")
## 
###information flow
p3<-rankNet(cellchat_1,
            mode="comparison",
            color.use = c("#94cec7","#f0dec1"),
            thresh=0.001,
            stacked = T,
            do.stat = T,#Wilcox
            bar.w = 0.8,
            font.size= 10,
            do.flip = F)
ggsave("Rank signaling networks.pdf",p3,width = 5,height=6.5)

##specific pathways
###M
pathways<-c("IL17","PROS","CX3C","IL16","GDF")
for (i in pathways){
  file<-paste(i,"pathway in lymph nodes",sep = " ")
  pdf(paste0(file,".pdf",sep = " "),width = 6,height = 6)
  netVisual_chord_cell(cellchat_m,
                       sources.use = c(1,2,3,4,6,8),
                       targets.use = c(1,2,3,4,6,8),
                       remove.isolate = T,
                       signaling = i,
                       title.name = file)
  dev.off()
}

p_pathways<-c("APRIL","IFN-I")
for (i in p_pathways){
  file<-paste(i,"pathway in primary tumors",sep = " ")
  pdf(paste(file,".pdf",sep = " "),width = 6,height = 6)
  netVisual_chord_cell(cellchat_p,
                       sources.use = c(1,2,3,4,6,8),
                       targets.use = c(1,2,3,4,6,8),
                       remove.isolate = T,
                       signaling = i,
                       title.name = file)
  dev.off()
}

##L-R(M)
netVisual_bubble(cellchat_m,
                 sources.use = c(1,2,6,3),
                 targets.use = c(1,2,6,3),
                 #comparison = c(1,2),
                 remove.isolate = T,
                 signaling = c("CCL","CXCL","GDF","IL17"),
                 #max.dataset = 2,
                 #color.text = c("#008B8B","#DEB887"),                     
                 #title.name="Increased signaling in Metastasis",
                 angle.x = 45)




##细胞通讯模式(netP)
library(NMF)
library(ggalluvial)

#outgoing
selectK(cellchat_m,pattern="outgoing")
n=3
cellchat_m<-identifyCommunicationPatterns(cellchat_m,
                                          pattern = "outgoing",
                                          k=n,
                                          width = 12,height=18,
                                          font.size = 8)
netAnalysis_river(cellchat_m,
                  cutoff = 0.9,
                  do.order = F, #F
                  pattern = "outgoing",
                  main.title = "Outgoing communication patterns of Lymph nodes",
                  color.use.pattern =c("#FF6347","#1E90FF","#228B22"),
                  font.size = 2.8)

##incoming
selectK(cellchat_m,pattern="incoming")
n1=4
cellchat_m<-identifyCommunicationPatterns(cellchat_m,
                                          pattern = "incoming",
                                          k=n1,
                                          width = 12,height=18,
                                          font.size = 8)
netAnalysis_river(cellchat_m,
                  cutoff = 0.9,
                  do.order = F, #F
                  pattern = "incoming",
                  main.title = "Incoming communication patterns of Lymph nodes",
                  color.use.pattern =c("#FF6347","#fddf8b","#228B22","#1E90FF"),#,"#2b6a99","#6A5ACD"),
                  font.size = 2.8)

##################PART3: sub_mac########################
library(Seurat)
library(harmony)

################### plot,annotation and score of polarization ##################################
sce_mac<-subset(sce_combined,subset=(celltype_1=="Macrophages"))

sce_mac<-CreateSeuratObject(counts = sce_mac@assays$RNA$counts,
                            meta.data = sce_mac@meta.data)
Idents(sce_mac)<-sce_mac$orig.ident

sce<-NormalizeData(sce_mac,
                   normalization.method = "LogNormalize",
                   scale.factor = 10000)
sce<-FindVariableFeatures(sce)
sce<-ScaleData(sce,features = rownames(sce))#,features = VariableFeatures(sce))
sce<-RunPCA(sce,
            features = VariableFeatures(sce),
            npcs = 50)
ElbowPlot(sce,ndims = 35) #ndim=30

sce[["RNA"]] <- split(sce[["RNA"]], f = sce$orig.ident)
sce<-IntegrateLayers(sce,
                     method = HarmonyIntegration,
                     orig.reduction="pca",
                     new.reduction="harmony",
                     verbose=T) 

sce_1<-FindNeighbors(sce,
                     reduction = "harmony",
                     dims = 1:30)
sce_1<-FindClusters(sce_1,resolution = 0.1)#seq(0.1,0.5,0.1))
##resolution
library(clustree)
clustree(sce_1@meta.data,
         prefix="RNA_snn_res.")+
  coord_flip() #nc=10

#plot
sce_1_1<-RunUMAP(sce_1,
                 reduction = "harmony", 
                 n.neighbors = 30L,#
                 min.dist = 0.3,#
                 dims = 1:30)
library(tidydr)
library(ggplot2)
DimPlot(sce_1_1,
        reduction = "umap",
        group.by = "RNA_snn_res.0.1",
        shuffle = T,
        pt.size=0.1,
        alpha = 0.1,
        label = F,
        repel = TRUE,
        raster=FALSE)+
  labs(title = NULL)
Idents(sce_1_1)<-sce_1_1$RNA_snn_res.0.1

#scoring and annotation 
sce_1_1<-JoinLayers(sce_1_1)
mac_marker<-list(M1=c("CD68", "CD86", "FCGR3A", "IL1B", "TNF"),
                 M2=c("CD163", "CD209", "MRC1", "VSIG4", "CCL22")) 
sce_mac<-AddModuleScore(sce_1_1,
                        features=mac_marker[1],
                        name = "M1_score")
sce_mac<-AddModuleScore(sce_mac,
                        features=mac_marker[2],
                        name = "M2_score")
score_diff<-sce_mac$M1_score1-sce_mac$M2_score1 
quantiles<-quantile(score_diff, probs = c(0.25, 0.75))
threshold<-mean(quantiles)

sce_mac$subtype <- ifelse(
  score_diff > threshold, "M1",
  ifelse(score_diff < -threshold, "M2", "Mixed")
)
table(sce_mac$group,sce_mac$subtype)
write.table(score,"mac_poloarization.txt",quote = F,sep = "\t",row.names = T)

data<-FetchData(sce_mac,c("group","subtype"))
cell_count<-data %>% count(group,subtype)
total_count<-cell_count %>% group_by(group) %>% summarize(total=sum(n))
cell_count<-cell_count %>% left_join(total_count,by="group")
cell_count<-cell_count %>% mutate(percentage=n/total*100)

comparison<-list(c("metastasis","primary"))

p1<-ggplot(cell_count,aes(group,percentage,fill=subtype))+  
  geom_bar(stat = "identity",
           width = 0.8,size = 1)+
  theme_classic() +
  labs(x='Subtype',y = 'Percentage')+
  scale_fill_manual(values = c('#9cd2ed','#94c58f','#ea9994'))+
  theme(axis.ticks.length=unit(0.1,'cm'))+
  theme(text = element_text(size=10,colour = "black"),
        axis.text.x = element_text(hjust=0.5,colour = "black"),
        axis.text.y= element_text(colour = "black"))
ggsave("p_m_subtype.pdf",p1,width = 3,height = 4)

#anno_plot
color_1<-c('#9cd2ed',"grey","grey")
color_2<-c("grey","grey",'#ea9994')
color_3<-c("grey",'#94c58f',"grey")
p1<-DimPlot(sce_mac, 
            label = F, 
            cols = color_1,
            repel = T)+
  labs(title = "M1")+
  theme(plot.title = element_text(hjust = 0.5))+
  NoLegend()
p2<-DimPlot(sce_mac, 
            label = F, 
            cols = color_2,
            repel = T)+
  labs(title = "M2")+
  theme(plot.title = element_text(hjust = 0.5))+
  NoLegend()
p3<-DimPlot(sce_mac, 
            label = F, 
            cols = color_3,
            repel = T)+
  theme(plot.title = element_text(hjust = 0.5))+
  labs(title = "Mixed")+
  NoLegend()
ggsave(file="mac.pdf",p1+p3+p2,width = 15,height = 5)


DimPlot(sce_mac,
        reduction = "umap",
        cols = c('#9cd2ed','#94c58f','#ea9994'),
        group.by = "subtype")+
  labs(title = NULL)

score<-FetchData(sce_mac,
                 vars = c("subtype","M1_score1", "M2_score1"))

library(ggsignif)
par(mfrow=c(1,2))
comparisons<-list(c("M1","Mixed"),
                  c("M2","Mixed"),
                  c("M1","M2"))
p1<-ggplot(score,aes(x=subtype,y=M1_score1,fill = subtype))+
  geom_boxplot(fill= c('#9cd2ed','#94c58f','#ea9994'))+
  labs(x="Subtype", y="M1 score")+
  geom_signif(comparisons = comparisons,
              step_increase = 0.3, #minimize overlap of additional comparison
              map_signif_level = T,test = wilcox.test)+
  theme_classic()
p2<-ggplot(score,aes(x=subtype,y=M2_score1,fill = subtype))+
  geom_boxplot(fill= c('#9cd2ed','#94c58f','#ea9994'))+
  labs(x="Subtype", y="M2 score")+
  geom_signif(comparisons = comparisons,
              step_increase = 0.3,
              map_signif_level = T,
              test = wilcox.test)+
  theme_classic()
p1+p2

score_diff<-sce_mac$M1_score1-sce_mac$M2_score1 
sce_mac$score_diff<-score_diff

score<-FetchData(sce_mac,
                 vars = c("subtype","M1_score1", "M2_score1","score_diff"))
score$subtype<-factor(x=score$subtype,levels = c("M1","Mixed","M2"))

library(ggsignif)
par(mfrow=c(1,2))
comparisons<-list(c("M1","Mixed"),
                  c("M2","Mixed"),
                  c("M1","M2"))

pdf("mac_polarization_violin.pdf",width = 2,height = 5)
ggplot(score,aes(x=subtype,y=score_diff,fill = subtype))+
  geom_violin(position=position_dodge(width=0.1),scale='width')+#小提琴
  geom_boxplot(alpha=1,outlier.size=0,size=0.3,width=0.2,fill="white")+#小提琴中的箱线图
  labs(x="Subtype", y="Polatrization score")+
  geom_signif(comparisons = comparisons,
              step_increase = 0.15, #minimize overlap of additional comparison
              map_signif_level = T,
              test = wilcox.test)+
  scale_fill_manual(values = c('#9cd2ed','#92c58f','#ea9992'))+
  mytheme+
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.title = element_text(color = "black",
                                  face="bold",
                                  size = 15),
        axis.text= element_text(color = "black",
                                size=12))
dev.off()

metadata_1<-sce_mac@meta.data
##分别计算P和M的细胞亚群中含有的细胞数量
cell_count<-metadata_1 %>% count(group,subtype)
##计算P/M的细胞总数
total_count<-cell_count %>% group_by(group) %>%
  summarise(total=sum(n))
cell_count<-cell_count %>% left_join(total_count,by="group")
##计算比例
cell_count<-cell_count %>% mutate(percentage= n/total*100)

cell_count$group<-as.factor(cell_count$group)

ggplot(cell_count, aes(x=group, y=percentage,alluvium = subtype)) +  
  geom_alluvium(aes(fill= subtype), 
                alpha= 0.2, width = 0.2) + 
  geom_bar(stat="identity",aes(fill=subtype), width = 0.2) + 
  scale_y_continuous(expand = c(0,0)) + 
  scale_fill_manual(values=c('#9cd2ed','#92c58f','#ea9992'))+ 
  mytheme + 
  labs(x="Group",y="Percentage",legend="Subtype")+
  theme(panel.background = element_rect(fill="white", colour="white", size=0.25), 
        axis.line = element_line(colour="black", size=0.5), 
        axis.title = element_text(size=13, color="black"), 
        axis.text = element_text(size=12, color="black"), 
        legend.text = element_text(size =10), 
        aspect.ratio = 1,  
        plot.title = element_text(size = 10), 
        axis.text.x = element_text(angle = 25, hjust = 1) 
  ) + 
  #guides(fill = guide_legend(reverse = TRUE))+
  coord_flip()

library(ggradar)
library(magrittr)
cell_count_1<-cell_count %>%
  select(group,subtype,percentage) %>%
  mutate(percentage=percentage/100)
cell_count_2<-data.frame(Group=c("Metastasis","Primary"),
                         M1=c(0.32522562,0.59608111),
                         M2=c(0.20208027,0.06895269),
                         Mixed=c(0.27269390,0.33296621))

ggradar(cell_count_2,#绘图数据
        values.radar=c(0,50,100),#雷达图的最低值，中间值与最大值
        centre.y=0,
        group.colours =c("#E1BD83","#299D8F"))+#通过0-1，设置雷达图中间空心圆大小
  theme(legend.position=c(0.2,0),
        legend.justification=c(1,0),
        legend.text=element_text(size=12),
        legend.key=element_rect(fill=NA,color=NA),
        legend.background=element_blank())

ggradar(cell_count_2,
        grid.min = 0, #网格线最小值
        grid.mid = 0.5, #网格线均值
        grid.max = 1.0, #网格线最大值
        values.radar=c(0,50,100), #轴标签显示
        group.colours = c("#E1BD83","#299D8F"),
        group.point.size = 2.5,#分组点大小
        group.line.width = 0.5, #线宽
        background.circle.colour = 'grey', #背景填充色
        background.circle.transparency = 0, #背景填充不透明度(这里改为0可去掉背景填充)
        legend.position = 'none', #图例位置
        fill= TRUE, #各分组是否填充色
        fill.alpha = 0.2 #分组填充色不透明度
)


####################### DEGs (M1/M2) ########################
library(Seurat)
library(MAST)
library(tidyverse)

mac_deg<-FindMarkers(sce_mac,
                     test.use="MAST",
                     logfc.threshold = 0.25,
                     min.pct = 0.1,
                     ident.1 = "M2", 
                     ident.2 = "M1") 

write.csv(mac_deg,file="mac_marker_mast_raw.csv")

mac_deg_1<-mac_deg[which((mac_deg$p_val_adj<0.05) & abs(mac_deg$avg_log2FC)>1.0),]
mac_deg_1$g<-ifelse(mac_deg_1$avg_log2FC>0,"UP","DOWN")
table(mac_deg_1$g)
write.csv(mac_deg_1,file="mac_marker.csv")

#添加上下调信息
p<-0.05
log2fc<-1.0

mac_deg$group<-as.factor(
  ifelse(mac_deg$p_val_adj<0.05 & abs(mac_deg$avg_log2FC)>1.0,
         ifelse(mac_deg$avg_log2FC>1.0,"UP","DOWN"),"NOT"))
table(mac_deg$group)

################# KEGG analysis ####################
library(clusterProfiler)
library(org.Hs.eg.db)

genename<-mac_deg_1$X
gene_map <- select(org.Hs.eg.db, keys=genename, 
                   keytype="SYMBOL", columns=c("ENTREZID"))
head(gene_map)

data<-merge(mac_deg_1,gene_map,
            by.x="gene",by.y="SYMBOL")
gcSample<-split(data$ENTREZID,data$group)

kegg_res<-compareCluster(gcSample,
                         fun="enrichKEGG",
                         organism="hsa",
                         pvalueCutoff=0.05,
                         qvalueCutoff=0.05)
kegg_res_1<-kegg_res@compareClusterResult

#ENTREZID -> Symbol
Symbol<-mapIds(get("org.Hs.eg.db"),
               keys=mac_deg_1$gene,
               keytype="SYMBOL",
               column="ENTREZID")
for(i in 1:dim(kegg_res_1)[1]){
  arr=unlist(strsplit(as.character(kegg_res_1[i,"geneID"]),split="/"))
  gene_names=paste(unique(names(Symbol[Symbol %in% arr])),collapse="/")
  kegg_res_1[i,"geneID"]=gene_names
}

kegg_res_1<-kegg_res_1[order(kegg_res_1$Count,decreasing = T),]
kegg_res_meta<-kegg_res_1[kegg_res_1$category=="Metabolism",]
write.csv(kegg_res_meta,file="kegg_res_meta.csv")
write.csv(kegg_res_1,file="kegg_res_m41.csv")


kegg_res_2<-kegg_res_1[kegg_res_1$category!="Human Diseases",]
kegg_res_2<-kegg_res_2[kegg_res_2$Cluster=="UP",]

kegg_res_2<- kegg_res_2 %>%
  arrange(p.adjust) %>%
  dplyr::mutate(Description = factor(Description, levels = rev(unique(Description))))

kegg_res_2$pval_log <- -log10(kegg_res_2$p.adjust)
scale_factor <- max(kegg_res_2$pval_log) / max(kegg_res_2$RichFactor)

ggplot(kegg_res_2, aes(y = reorder(Description, pval_log))) +
  geom_bar(aes(x = pval_log,fill=pval_log), stat ="identity") +
  geom_path(aes(x = RichFactor * scale_factor, 
                y = reorder(Description, pval_log), group =1),
            color ="black", size =0.75) +
  geom_point(aes(x = RichFactor * scale_factor),
             shape =21,
             fill ="#ae5252",
             color ="black",
             size =3) +
  scale_fill_gradient(low ="#f7d8d5", high = "#ea9994") +
  scale_x_continuous(
    name ="-log10(adj.P.Val)",
    sec.axis = sec_axis(~ . / scale_factor, name ="Rich Factor")
  ) +
  labs(y ="",legend="-log10(adj.P.Val)") +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill =NA, color =NA),
    panel.grid = element_blank(),
    panel.border = element_rect(colour ="black", fill =NA, linewidth =1),
    axis.text= element_text(color ="black", size =12),
    axis.title = element_text(color ="black",face="bold",size =15),
    axis.ticks = element_line(colour ="black", linewidth =1),
    legend.text = element_text(size =12),
    legend.title = element_text(size =12)
  )

expr<-sce_mac@assays$RNA$scale.data
group<-FetchData(sce_mac,c("subtype"))
group<-data.frame(sampleID=rownames(group),subtype=group$subtype)
g1<-group[which(group$subtype=="M1"),]
g2<-group[which(group$subtype=="M2"),]

marker<-c("CCL22","CCL18","CXCL12","IGF1")
expr_1<-expr[marker,]

g1.expr<-expr_1[,g1$sampleID]
g2.expr<-expr_1[,g2$sampleID]

g.expr<-cbind(g1.expr,g2.expr)
g.expr<-t(g.expr)
g.expr<-data.frame(sampleID=rownames(g.expr),g.expr)

g.expr<-merge(g.expr,group,by="sampleID")

pdf("m12_box_IGF1.pdf",width=2,height=2.7)
ggplot(g.expr,aes(x=subtype,y=IGF1,fill = subtype))+
  geom_violin(position=position_dodge(width=0.1),scale='width')+
  geom_boxplot(alpha=1,outlier.size=0,size=0.3,width=0.4,fill="white")+
  labs(x=" ", y=" ")+
  ylim(0,7.5)+
  stat_compare_means(data = g.expr,
                     aes(x=subtype,y=IGF1, color = subtype),
                     method= 'wilcox.test',
                     label= 'p.signif', 
                     label.x = 1.35,
                     label.y = 7.5,
                     method.args = list(alternative = 'two.sided'))+
  scale_fill_manual(values=c('#9cd4ed','#ea9994'))+
  theme_minimal()+
  theme(legend.position = "none",
        panel.border = element_rect(colour ="black", 
                                    fill =NA, linewidth =1),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black",size=14))
dev.off()

############### Mac_Cytokine network ###############
cytokine<-read.csv("Cytokine_Genelist.csv")
cytokine<-cytokine[which(cytokine$Species=="human"),]
cytokine<-unique(cytokine)
mac_deg<-read.csv("mac_marker.csv")

mac_deg<-mac_deg[which(mac_deg$group=="UP"),]

a_2<-intersect(mac_deg$X,cytokine$Cytokine)
write.table(a,"mac_cytokine.txt",quote = F,row.names = F)

mac_cytokine<-mac_deg[mac_deg$X %in% a_2,]
cytokine<-cytokine[cytokine$Cytokine %in% a_2,1:2]
cytokine<-unique(cytokine)

cyto_network<-data.frame(Network=rep("M2",nrow(cytokine)),cytokine,Value=rep(1,nrow(cytokine)))

write.csv(cyto_network,"M2_cytokine_network.csv",row.names = F)

# node
df_node<-data.frame()

for (i in 1:(length(cyto_network)-1)){
  group<-colnames(cyto_network)[i]
  data<-cyto_network[c(i,4)] %>% 
    group_by(Level=!!sym(group)) %>% 
    summarise(size=sum(Value),
              level=i)
  df_node <- bind_rows(df_node, data)
}

cyto_network_1<-cyto_network[1:3]
cyto_network_1$group<-ifelse(cyto_network_1$Cytokine=="CCL13","g1",
                             ifelse(cyto_network_1$Cytokine=="CCL22","g2",
                                    ifelse(cyto_network_1$Cytokine=="EBI3","g3","g2")))
df3<-unique(melt(cyto_network_1,id.vars=c("group")))[c(1,3)]
df3$group[df3$value=="M2"]<-"g5"
colnames(df3)[2]<-"Level"
df_node <- merge(df_node, unique(df3), by = "Level")

# edge
df_edge_1<-cyto_network %>% distinct(from=Network,to=Cytokine)
df_edge_2<-cyto_network %>% distinct(from=Cytokine,to=TF)
df_edge <-rbind(df_edge_1, df_edge_2)

#添加边的颜色
df_edge<-df_edge%>%
  mutate(
    linecolor=ifelse(df_edge$to=="CCL13"|df_edge$to=="BCL6"|
                       df_edge$to=="STAT6"|df_edge$to=="YY1","color1",
                     ifelse(df_edge$to=="CCL22"|df_edge$to=="NFKB1"|
                              df_edge$to=="NFKB2"|df_edge$to=="RELA"|
                              df_edge$to=="RELB","color2",
                            ifelse(df_edge$to=="EBI3"|df_edge$from=="EBI3",
                                   "color3","color2")))
  )
df_edge[18,3]<-"color3"

# create graph
df <-tbl_graph(df_node,df_edge)
ggraph(df, layout ='dendrogram', circular =T) +
  geom_edge_diagonal(aes(color=linecolor),
                     linewidth=0.7,
                     show.legend = F) +
  scale_edge_color_manual(values = c("#d78b99", "#88beaa","#f9e17a","#97a9d3"))+
  geom_node_point(aes(color=group,size = size),
                  show.legend = F) +  
  scale_color_manual(values = c("#d78b99", "#88beaa","#f9e17a","#97a9d3","#afb0b2"))+
  scale_size_continuous(range = c(8,20))+
  theme_void()+
  coord_fixed() +                               
  geom_node_text(aes(x=1.12*x, y=1.12*y,
                     label = Level,
                     angle=-((-node_angle(x,y)+90) %% 180)+90),
                 size=2,repel = F,color="black",
                 show.legend = F,fontface="bold") +                     
  theme(plot.background =element_rect(fill ="#FFFFFF", 
                                      color = NA)) 

################# TF-CancerHallmark ###################
genelist<-unique(df3$Level)
genelist<-genelist[-1]
write.table(genelist,"cytokine_tf.txt",
            quote = F,row.names = F)
hallmark<-read.csv("tf_hallmarks.csv",header = T)
hallmark<-hallmark[order(hallmark)]

pdf("Hallmark Enrichment.pdf",width=5,height = 6)
ggplot(hallmark,aes(x=-log10(Adjusted.P.value),y=Term))+
  geom_col(aes(fill = Term),
           width = 0.1) +
  geom_point(aes(color = Term,size = hallmarksratio))+
  geom_text(aes(y=Term),label=hallmark$Term,nudge_x=0.01)+
  theme_bw()+
  theme(axis.text.y = element_blank()) +
  scale_color_manual(values = mycol) +
  scale_fill_manual(values = mycol)+
  labs(x = '-log10(adj.P.Val)', y = "", title = 'Hallmark Enrichment') +
  theme(
    plot.title = element_text(hjust = 0.5, face = 'bold'),
    panel.grid = element_blank(),
    axis.title = element_text(size = 14,color="black",face = "bold"),
    axis.text = element_text(size = 14,color = "black"))
dev.off()

################## PART4: Drug2cell ######################
library(ggplot2)

df<-read.csv('M2_drug2cell.csv',header = T)

ggplot(df,aes(x=drug_score,y=names,fill = log2fc))+
  geom_bar(stat="identity",aes(fill=log2fc), width = 0.4)+
  theme_classic()+ 
  labs(x="Score",y="",legend="log2FC")+
  scale_fill_continuous(low="#eeecdf",high="#f69b80")+
  theme(panel.background = element_rect(fill="white", colour="white", size=0.45), 
        axis.line = element_line(colour="black", size=0.5), 
        axis.text = element_text(size=12,color="black"), 
        legend.text = element_text(size =10), 
        aspect.ratio = 1,  
        plot.title = element_text(size = 10)
  )

##DGIdb
interaction<-read.delim("DGIdb_interactions.tsv",sep = "\t")
drug_name<-df$names
drug_name<-sub("^.*\\|", "", drug_name)

dt<-interaction[which(interaction$drug_claim_name %in% drug_name),]

dt_1<-data.frame(drug_name=dt$drug_claim_name,
                 gene_name=dt$gene_name)
library(ggalluvial)
library(ggplot2)
library(RColorBrewer)
library(cols4all)
library(tidyverse)
library(ggsankey)

data<-to_lodes_form(dt_1[,1:ncol(dt_1)],
                    axes = 1:ncol(dt_1),
                    id = "Cohort")
data$Freq <- 1

# 从调色板中选择颜色
mycol<- c4a('rainbow_wh_rd',53)
mycol<- sample(mycol, length(mycol))
##colors <- rainbow(250)
# 绘制桑基图

#1.
ggplot(data,
       aes(x = x, stratum = stratum, alluvium = Cohort,
           fill=stratum,label=stratum)) +
  scale_x_discrete(expand = c(0, 0)) +
  geom_flow(width = 0.8) + # 修改线和方块的间隔
  geom_stratum(alpha = 0.5,width = 0.8) + # 修改方块透明度和宽度
  geom_text(stat = "stratum",size = 4.5,color="black") +
  theme(legend.position = "none") +
  scale_fill_manual(values = mycol) +
  labs(title ="Drug-Pathway-Target",x="",y="" )+ # 修改标题
  theme_bw() + #去除背景色
  theme(axis.line = element_blank(), # 去除xy轴
        axis.ticks = element_blank(), # 去除xy轴的ticks
        axis.text.y  = element_blank(), # 这只去掉y轴的文字
        panel.grid =element_blank(), # 去除背景网格
        panel.border = element_blank()) + # 去除背景边框
  guides(fill ="none" )  # 去除图例

#2.
#绘图所需数据格式转换：
dt_2<- dt_1 %>% make_long(drug_name, gene_name)

#指定因子,调整绘图显示顺序：
dt_2$node <- factor(dt_2$node,levels = c(rev(unique(dt_1$drug_name)),
                                         rev(unique(dt_1$gene_name))))
head(dt_2)

mycol<- c4a('rainbow_wh_rd',64)
mycol<- sample(mycol, length(mycol))
p<- ggplot(dt_2, aes(x = x, next_x = next_x, node = node, next_node = next_node,
                     fill= node, label = node)) +
  scale_fill_manual(values = mycol)

p1<- p + geom_sankey(flow.alpha = 0.5,#条带不透明度
                     smooth= 7,#条带弯曲度
                     width= 0.2) +#节点宽度
  geom_sankey_text(size = 5, color = 'black') +
  theme_void() +
  theme(legend.position = 'none')#隐藏图例
p1

############### PART5: ST data analysis ###############################
options(stringsAsFactors = F)
library(ggsci)
library(dplyr) 
library(future)
library(Seurat)
library(clustree)
library(cowplot)
library(data.table)
library(ggplot2)
library(patchwork)
library(stringr)
library(qs)
library(Matrix)

getwd()
dir<-"./ST/"
samples<-list.files()

scelist<-lapply(samples,function(pro){
  print(pro)
  #read h5 file
  data<-Read10X_h5(filename=paste0(dir,pro,"/raw_feature_bc_matrix.h5"))
  object<-CreateSeuratObject(counts=data,
                             assay = "Spatial",
                             min.cells = 3,
                             project = pro)
  #read hires image
  image<-Read10X_Image(image.dir = paste0(dir,pro),
                       image.name = "tissue_hires_image.png",
                       filter.matrix = T)
  image<-image[Cells(x=object)]
  DefaultAssay(object = image) <- "Spatial"
  #add image into object
  object[[pro]]<-image
  object@images[[1]]@scale.factors$lowres <- object@images[[1]]@scale.factors$hires
  return(object)
})

names(scelist)<-samples
#merge
sce<-merge(scelist[[1]],scelist[-1],add.cell.ids=samples)
sce<-JoinLayers(sce)

dim(sce)
table(sce$orig.ident)
VlnPlot(sce,features = c("nCount_Spatial","nFeature_Spatial"),pt.size = 0.3)

SpatialFeaturePlot(sce,features = "nCount_Spatial",
                   pt.size.factor = 2)
SpatialFeaturePlot(sce,features = "nFeature_Spatial",
                   pt.size.factor = 2)

#reducing dimensions and clustering
mito_genes <- grep("^MT-", rownames(sce),ignore.case = T, value = T) 
sce<- PercentageFeatureSet(sce, 
                           features = mito_genes, 
                           col.name = "percent_mito")
#filter spots
sce<-subset(sce,subset = nFeature_Spatial > 200)

#normaliztion
options(future.globals.maxSize= 5*1024*1024^2)#
sce_1<-SCTransform(sce,assay="Spatial",verbose = T)
sce_1<-RunPCA(sce_1,assay = "SCT")
sce_1<-FindNeighbors(sce_1,reduction = "pca",dims = 1:30)
sce_1<-FindClusters(sce_1,resolution = 0.8) #n_dims=19
sce_1<-RunUMAP(sce_1,reduction = "pca",dims = 1:30)

p1<-DimPlot(sce_1,
            reduction = "umap",
            cols = clusterCols)+
  theme_dr(xlength = 0.2, 
           ylength = 0.15,
           arrow = grid::arrow(length = unit(0.15, "inches"),
                               type = "closed")) +
  theme(panel.grid = element_blank(),
        axis.title = element_text(face = 2,hjust = 0.03)) +
  labs(title = "GSE190811 ST")+
  theme(axis.title = element_text(color = "black",
                                  face="bold",
                                  size = 12))

ggsave("GSE190811_dimplot.pdf",p1,width = 6,height = 6)

##1. Immune infiltration
library(xCell)
xCell<-xCellAnalysis(sce_1[["SCT"]]@data, 
                     rnaseq = TRUE, # RNA-seq
                     parallel.sz = 1, 
                     parallel.type = "SOCK") 
rownames(xCell)<-make.names(xCell)

celltypes<-rownames(xCell)

#
for(i in celltypes){
  print(i)
  sce_2<-AddMetaData(sce_2,metadata = xCell[i,],col.name = i)
}

SpatialFeaturePlot(sce_2,features = "Epithelial cells",
                   pt.size.factor = 2)

sce_1$ImmuneScore<-sce_2$ImmuneScore
sce_1$StromaScore<-sce_2$StromaScore
sce_1$MicroenvironmentScore<-sce_2$MicroenvironmentScore

SpatialFeaturePlot(sce_1,features='MicroenvironmentScore')

immune_score<-FetchData(sce_4,c("seurat_clusters","ImmuneScore",
                                "StromaScore","MicroenvironmentScore"))
colnames(immune_score)[1]<-"cluster"

immune_score_1<-immune_score[,1:4]
immune_score_4<-immune_score[,c(1,3)]
immune_score_3<-immune_score[,c(1,4)]

#分组求均值
immune_score_1<-aggregate(immune_score_1$ImmuneScore,by=list(cluster=immune_score_1$cluster),mean)
colnames(immune_score_1)[4]<-"ImmuneScore"

immune_score_4<-aggregate(immune_score_4$StromaScore,by=list(cluster=immune_score_4$cluster),mean)
colnames(immune_score_4)[4]<-"StromaScore"

immune_score_3<-aggregate(immune_score_3$MicroenvironmentScore,by=list(cluster=immune_score_3$cluster),mean)
colnames(immune_score_3)[4]<-"MicroenvironmentScore"

immune_score<-merge(immune_score_1,immune_score_4,by="cluster")
immune_score<-merge(immune_score,immune_score_3,by="cluster")

library(tidyr)

#convert data from wide to long format
immune_score<- immune_score %>% pivot_longer(cols=c('ImmuneScore', 'StromaScore', 'MicroenvironmentScore'),
                                             names_to='Score',
                                             values_to='Value')

ggplot(immune_score, aes(x=cluster, y=Value)) + 
  geom_line(aes(group=Score,color=Score)) +
  scale_color_manual(values=clusterCols)

pdf("xCell_Score.pdf",width = 8,height = 5)
ggplot(immune_score,aes(x=cluster, y=Value,group=Score,color=Score,shape=Score))+
  geom_point()+
  geom_line()+
  scale_color_manual(values=c("#734c81","#547db1","#5e997b"))+
  xlab("Cluster")+
  ylab("Score")+
  mytheme +
  theme(panel.grid = element_blank(),
        axis.title = element_text(color = "black",
                                  face="bold",
                                  size = 15),
        axis.text= element_text(color = "black",
                                size=15))
dev.off()

##2.GSVA
library(Seurat)
library(GSVA)
library(tidyverse)
library(pheatmap)
library(clusterProfiler)
library(gson)

##MSigDB-genelist
library(msigdbr)
library(dplyr)

#
hallmarks<-msigdbr(species = "Homo sapiens",
                   db_species = "HS",
                   collection = "H")%>%
  dplyr::select(gs_name,gene_symbol)
hallmark_geneset<-hallmarks %>% split(x = .$gene_symbol,
                                      f = .$gs_name) #list
save(hallmark_geneset,file="MSigdb_hallmark_geneset_50.RData")

matrix<-gsva(expr=expr,
             gset.idx.list =hallmark_geneset,
             kcdf="Poisson",
             method="ssgsea",
             abs.ranking=T,
             parallel.sz=3)
rownames(matrix)<-gsub("HALLMARK_","",rownames(matrix))

##metastasis associated biological processes
#1. angiogenesis
sce_1$Angiogenesis<-matrix[4,]
SpatialFeaturePlot(sce_1,features='Angiogenesis')
ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=Angiogenesis,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  theme_classic()+
  theme(legend.position="none")+
  labs(title="Angiogenesis",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

#2.EPITHELIAL_MESENCHYMAL_TRANSITION
gmtfile<-"./HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION.v2024.1.Hs.gmt"
p1<-ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=EMT,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  mytheme+
  theme(legend.position="none")+
  labs(title="EMT",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

#3. OXIDATIVE_PHOSPHORYLATION
gmtfile1<-"./HALLMARK_OXIDATIVE_PHOSPHORYLATION.v2024.1.Hs.gmt"
p2<-ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=OXPHOS,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  theme_classic()+
  theme(legend.position="none")+
  labs(title="OXPHOS",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

#4. FATTY_ACID_METABOLISM
gmtfile2<-"./HALLMARK_FATTY_ACID_METABOLISM.v2024.1.Hs.gmt"

hallmark2<-read.gmt(gmtfile2)
hallmark2$term<-gsub('HALLMARK_','',hallmark2$term)
hallmark.list2<-hallmark2%>%split(.$term)%>%lapply("[[",2)

expr<-as.matrix(sce_1@assays$SCT$counts)

fam_matrix<-gsva(expr=expr,
                 gset.idx.list =hallmark.list2,
                 kcdf="Poisson",
                 method="ssgsea",
                 abs.ranking=T,
                 parallel.sz=3)

##add to Seurat object
sce_1$FAM<-fam_matrix[1,]

##
SpatialFeaturePlot(sce_1,features='FAM')

p3<-ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=FAM,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  theme_classic()+
  theme(legend.position="none")+
  labs(title="FAM",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

ggsave(filename = "ST_boxplot_EMT.pdf",p1,width = 8,height = 4)
ggsave(filename = "ST_boxplot_OXPHOS.pdf",p2,width = 8,height = 4)
ggsave(filename = "ST_boxplot_FAM.pdf",p3,width = 8,height = 4)
ggsave(filename = "ST_boxplot_ALL.pdf",p1+p2+p3,width = 20,height = 4)

#5.GLYCOLYSIS
sce_1$Glycolysis<-matrix[19,]
SpatialFeaturePlot(sce_1,features='Glycolysis')
ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=Glycolysis,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  theme_classic()+
  theme(legend.position="none")+
  labs(title="Glycolysis",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

#6.Hypoxia
sce_1$Hypoxia<-matrix[22,]
SpatialFeaturePlot(sce_1,features='Hypoxia')
ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=Hypoxia,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  theme_classic()+
  theme(legend.position="none")+
  labs(title="Hypoxia",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

#7. INFLAMMATORY_RESPONSE
sce_1$InflammatoryResponse<-matrix[25,]
SpatialFeaturePlot(sce_1,features='InflammatoryResponse')
ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=InflammatoryResponse,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  theme_classic()+
  theme(legend.position="none")+
  labs(title="Inflammatory Response",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

#8.PI3K_AKT_MTOR_SIGNALING
sce_1$PI3K_AKT_MTOR<-matrix[40,]
SpatialFeaturePlot(sce_1,features='PI3K_AKT_MTOR')
ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=PI3K_AKT_MTOR,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  theme_classic()+
  theme(legend.position="none")+
  labs(title="PI3K_AKT_MTOR",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))

#9.TGF_BETA_SIGNALING
sce_1$TGF_BETA<-matrix[44,]
SpatialFeaturePlot(sce_1,features='TGF_BETA')
ggplot(sce_1@meta.data,aes(x=seurat_clusters,y=TGF_BETA,fill = seurat_clusters))+
  geom_half_violin(aes(fill=seurat_clusters),position=position_nudge(x=0.26),side="r",width=1.8,color=NA)+
  geom_boxplot(aes(fill=seurat_clusters),width=0.3,size=1,outlier.color=NA,position=position_nudge(x=0.2))+
  scale_fill_manual(values = clusterCols)+ 
  theme_classic()+
  theme(legend.position="none")+
  labs(title="TGF_BETA",x="Clusters", y="Enrichment Score")+
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5))


#### Hallmark Correlation
dt<-sce_1@meta.data[,c(10,15:23)]

library(Hmisc)
library(dplyr)
library(linkET)
library(ggplot2)


target_factors <- c("Epithelial cells")
hallmark_factors <- setdiff(colnames(dt), target_factors)

dt_h<-dt[,hallmark_factors]
colnames(dt_h)<-c("EMT","OXPHOS","FAM",
                  "Angio","Glyco","Hypoxia",
                  "Inflam","PI3K","TGF")

colnames(dt)[2:10]<-c("EMT","OXPHOS","FAM",
                      "Angio","Glyco","Hypoxia",
                      "Inflam","PI3K","TGF")

df_rcorr <- rcorr(as.matrix(dt), type = "pearson")
r <- df_rcorr$r  
p <- df_rcorr$P  

results <- data.frame(P = character(),
                      R = numeric(), 
                      Y = character(),
                      X = character(),
                      sig = character(), 
                      type = character(),
                      stringsAsFactors = FALSE)

for (y in target_factors) {  
  for (x in hallmark_factors) {    
    r_value <- r[x, y]    
    p_value <- p[x, y]
    significance <- ifelse(p_value < 0.05, "< 0.05", ">= 0.05")    
    sig <- ifelse(r_value > 0, ">0", "<0")    
    type <- ifelse(r_value > 0, "实线", "虚线")        
    results <- rbind(results, data.frame(P = significance, 
                                         R = round(r_value, 2), 
                                         Y = y, X = x, 
                                         sig = sig, type = type))  
  }
}

print(results)

cols <- c(">= 0.05" = "grey35", 
          "< 0.05" = "#1f294e", 
          "< 0.01" = "#D95F02")


qcorrplot(correlate(dt_h), type = "lower", diag = FALSE) +  
  geom_square() +  
  geom_text(aes(label = ifelse(p < 0.001, "***",                               
                               ifelse(p < 0.01, "**",                                      
                                      ifelse(p < 0.05, "*", "")))),            
            size = 5, color = "black") +   
  geom_couple(aes(    
    colour = P,            
    size = abs(R),       
    linetype = type,     
    from = Y, to = X       
  ),data = results, curvature = 0.15) + 
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(4,"PuOr")) +
  scale_size_continuous(range = c(0.1, 1)) +  
  scale_colour_manual(values = cols) +  
  guides(   
    size = guide_legend(title = "Correlation Strength",                        
                        override.aes = list(colour = "grey35"), order = 2),    
    colour = guide_legend(title = "P value",                         
                          override.aes = list(size = 3), order = 1),   
    fill = guide_colorbar(title = "Pearson's r", order = 3),   
    linetype = guide_legend(title = "Line Type", order = 4)  ) + 
  theme_minimal() +  
  theme(panel.grid = element_blank(),       
        axis.text.x = element_text(angle = 45, hjust = 1)) + 
  labs(title = "Hallmark Correlation with Lymph Node Metastasis",x="Hallmarks (X)",y="Hallmarks (Y)")
