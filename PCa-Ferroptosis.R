#####Core analytical steps for knowledge-guided network characterization#####

#####S1:Weighted Gene Co-expression Network Analysis (WGCNA)#####
#WGCNA was used to construct gene co-expression networks and identify key modules associated with clinical traits.
#input:Matrix expression: GSE88808_series_matrix.txt.gz, grouping information: data-2
#output:figure and Module Gene Table.csv

library(tidyverse)
library(dplyr)
library(stringr)
library(limma)
library(sva)
library(clusterProfiler)
library(tinyarray)
library(org.Hs.eg.db)
library(data.table)
library(stringr)
library(tidyverse)
library(tibble) 
library(stringr) 
library(limma) 
library(dplyr) 
library(affy) 
library(data.table) 
library(GEOquery) 
library(tidyverse) 
library(ggrepel) 

#####TCGA-PRAD
gz = getGEO(filename = "C:/GSE88808_series_matrix.txt.gz", getGPL = F) 
exp = exprs(gz)%>%as.data.frame() 
exp <- 2^exp
exp <- round(exp)
exp[is.na(exp)] = 0 
datexp <- exp
datexp = na.omit(datexp)
test = duplicated(datexp$Symbol)
table(test)
datEXP <- datexp
datEXP = as.data.frame(datEXP)

#group
data2 <- read.delim("data-2.txt", header = TRUE, sep = "\t",row.names = 1) 


library(WGCNA)

datexpr0 <- datEXP
datexpr0 <- as.data.frame(t(datexpr0))
datexpr0[1:4,1:4]
dim(datexpr0)

m.vars=apply(datexpr0,2,var)
expro.upper=datexpr0[,which(m.vars>quantile(m.vars,probs = seq(0,1,0.25))[3])]
datexpr0 <- data.matrix(expro.upper)
dim(datexpr0)
gsg <- goodSamplesGenes(datexpr0, verbose = 3)
gsg$allOK

if(!gsg$allOK){
  if(sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(datexpr0)[!gsg$goodGenes], collapse = ",")));
  if(sum(!gsg$goodSamples)>0)
    printFlush(paste("removing samples:", paste(rownames(datexpr0)[!gsg$goodSamples], collapse = ",")));
  datexpr0 = datexpr0[gsg$goodSamples, gsg$goodGenes]
}


sampletree <- hclust(dist(datexpr0),method = "average")
pdf(file = "1,clutering.pdf",width = 10, height = 8)
par(cex = 0.6)
par(mar = c(0,4,2,0))
plot(sampletree, main = "sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2)
dev.off()

abline(h = 55000, col = "red")


clust <- cutreeStatic(sampletree, 
                      cutHeight = 55000, 
                      minSize = 10)
table(clust) 
keepSamples <- (clust==1)
datexpr0 <- datexpr0[keepSamples, ]
data2 <- data2[keepSamples, ]
nGenes <- ncol(datexpr0)
nSamples <- nrow(datexpr0)



datexpr <- datexpr0
dattraits <- data2
sampletree2 = hclust(dist(datexpr), method = "average")
traitcolors = numbers2colors(dattraits, signed = FALSE)
pdf(file = "2,sample.pdf", width = 10, height = 8)
plotDendroAndColors(sampletree2, traitcolors,
                    groupLabels = names(dattraits),
                    main = "sample dendrogram and trait heatmap",
                    cex.main = 0.9)
dev.off()


powers = c(1:10,seq(from = 12, to=30, by=2))
sft = pickSoftThreshold(datexpr, powerVector = powers, verbose = 5)
sft$powerEstimate

cex1 = 0.85 
pdf(file = "3,cutoff.pdf", width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1) + 0.1)
plot(sft$fitIndices[,1],-sign(sft$fitIndices[,3])*sft$fitIndices[,2],
                              xlab="soft threshold (power)",
                              ylab="scale free topology model fit,signed R^2",type="n",cex.lab = 0.88,
                              main= "scale independence",
                              cex.main = 0.9)
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels = powers,cex = cex1,col = "red")
abline(h=cex1,col="red")
plot(sft$fitIndices[,1],sft$fitIndices[,5],
     xlab="soft threshold (power)",ylab="mean connectivity",type="n",cex.lab = 0.88,
     main= "mean connectivity",
     cex.main = 0.9)
text(sft$fitIndices[,1],sft$fitIndices[,5],labels = powers, cex = cex1,col="red")
dev.off()


power = sft$powerEstimate
power

net = blockwiseModules(datexpr, power = power,
                       TOMType = "unsigned",
                       minModuleSize = 50, 
                       reassignThreshold = 0,
                       mergeCutHeight = 0.3, 
                       deepSplit = 2, 
                       numericLabels = TRUE,
                       pamRespectsDendro = FALSE,
                       saveTOMs = TRUE,
                       saveTOMFileBase = "testTOM",
                       verbose = 3)
table(net$colors) 

mergedcolors = labels2colors(net$colors)
pdf(file = "4,cluterlabel.pdf",width = 10, height = 5)
plotDendroAndColors(net$dendrograms[[1]], mergedcolors[net$blockGenes[[1]]], 
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()


moduleLabels = net$colors
modulecolors = labels2colors(net$colors)
MEs = net$MEs
geneTree = net$dendrograms[[1]]
gm = data.frame(net$colors)
gm$color = modulecolors
head(gm)

genes = split(rownames(gm), gm$color)
save(genes, file = "genes-meta.Rdata")

nGenes = ncol(datexpr)
nSamples = nrow(datexpr)
MEs0 = moduleEigengenes(datexpr, modulecolors)$eigengenes
MEs = orderMEs(MEs0)
moduleTraitCor = cor(MEs, dattraits, use = "p")
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)

pdf(file = "5.heatmap.pdf", width = 8, height = 8)
textMatrix = paste(signif(moduleTraitCor, 2), "\n(", 
                   signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) = dim(moduleTraitCor)
par(mar = c(3, 8, 1, 1))

labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(dattraits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = "Module - trait relationships", 
               cex.main = 0.9)  
dev.off()

gene1 <- genes[["yellow"]]
gene1 <- as.data.frame(gene1)
colnames(gene1) <- "gene"
write.csv(gene1,file = "Module Gene Table.csv", row.names = FALSE)


####S2:Differentially gene identification#####
#DESeq2 was applied to screen differentially expressed genes from RNA-seq data.
#input:TCGA-PRAD.star_counts.tsv.gz, TCGA-PRAD.survival.tsv.gz, TCGA-PRAD.clinical.tsv.gz
#output:DESeq2.csv


library(data.table)
counts1 <- fread("./TCGA-PRAD.star_counts.tsv.gz")
library(tidyverse)
to_delete <- grep(pattern = "_PAR_Y", x = counts1$Ensembl_ID)
counts1 <- counts1[!to_delete,]
counts1 <- column_to_rownames(counts1,"Ensembl_ID")
counts2 <- 2^counts1 -1
counts2 <- round(counts2)

survival_data <- fread("./TCGA-PRAD.survival.tsv.gz")
clinical_data <- fread("./TCGA-PRAD.clinical.tsv.gz")
expr_sample<-colnames(counts2)
surv_sample<-survival_data$sample
valid_sample <- intersect(expr_sample,surv_sample)
counts3<- counts2[,valid_sample]
surv_dat1 <- column_to_rownames(survival_data,"sample")
surv_dat1 <- surv_dat1[valid_sample,]

sample_type <- str_split(colnames(counts3),pattern = '-',n=4,simplify = TRUE)
sample_type <- as.data.frame(sample_type)
sample_type <- sample_type[,"V4"]
unique(sample_type)
sample_group <- cbind(sample_type)
sample_group[,1] <- ifelse(sample_group[,1]=="11A","normal",
                           ifelse(sample_group[,1]=="11B","normal","tumor"))
rows <- sample_group[,1]=="tumor"
counts4 <- counts3
surv_dat2<-surv_dat1


gene_id <- rownames(counts4)
gene_id1 <- str_split(gene_id,"[.]",simplify = T)[,1]
library(org.Hs.eg.db)
gene_name <- mapIds(org.Hs.eg.db, gene_id1,"SYMBOL","ENSEMBL")
counts5 <- counts4
rownames(counts5) <- gene_id1
counts5 <- rownames_to_column(counts5,"gene_id")
gene_name <- cbind(gene_name)
gene_name <- as.data.frame(gene_name)
gene_name <- rownames_to_column(gene_name,"gene_id")

counts6 <- left_join(counts5,gene_name,by="gene_id")
counts6 <- relocate(counts6,gene_name,.after = gene_id)
counts6 <- column_to_rownames(counts6,"gene_id")
counts7 <- aggregate(.~gene_name, FUN=mean, data=counts6)
counts8<- column_to_rownames(counts7,"gene_name")
counts <- counts8


tumor <- sample_group[,1]=="tumor"
normal <- sample_group[,1]=="normal"

counts_tumor <- counts[,tumor]
counts_normal <- counts[,normal]

surv_tumor <- surv_dat2[tumor,]
surv_normal <- surv_dat2[normal,]

counts_training <- cbind(counts_tumor,counts_normal)

surv_tumor$type <- "tumor"
surv_normal$type <- "normal"
surv_traning <- rbind(surv_tumor,surv_normal)

library(BiocManager)
library(DESeq2)
diff_group <- surv_traning[,"type"] 
diff_group <- as.data.frame(diff_group) 
colnames(diff_group)<-c("type") 
diff_group$type <- as.factor(diff_group$type) 
counts_training <- round(counts_training) 
dds <-DESeqDataSetFromMatrix(countData=counts_training,
                             colData = diff_group,
                             design= ~type) 
dds <- DESeq(dds)
res <- results(dds,alpha=0.05)
res <- as.data.frame(res)
res$regulate <- ifelse(res$padj > 0.01, "unchanged",
                       ifelse(res$log2FoldChange > 1, "up-regulated",
                              ifelse(res$log2FoldChange < -1, "down-regulated", "unchanged")))

ressig <- subset(res,(abs(log2FoldChange)>1) & padj <0.05) 
ressig <- as.data.frame(ressig) 
write.csv(ressig,file = "DESeq2.csv")
diff_gene <- rownames(ressig) 


####S3: Ferroptosis knowledge-guided random walk with restart (RWR)####
#RWR algorithm was performed to rank core genes and mine key functional members in the protein-protein interaction network.
#Literature-repored known ferroptosis-related genes were used as the prior knowledge and seed nodes in the network
#input:nodes.txt, edges.txt
#output:top10%_CoreNet.txt, RWR_0.8_score.txt

library(BiocManager)
library(igraph)
library(dplyr)
library(supraHex)
library(Rgraphviz)
library(dnet)

#Define the function of RWR
RWRs.CN <- function(nodes,
                    edges,
                    r=0.8,
                    core=10) {
  #check the format of parameters
  if(length(which(nodes[,2]==1))*length(which(nodes[,2]==0)) <1)
  {
    stop("First param 'nodes' input error!
         Please input dataframe with two columns!
         for example: TP53,1
                      EGFR,0
                      KRAS,0")
  }
  else if(!class(edges) == "data.frame" ||
          ncol(edges) <2)
  {
    stop("Second param 'edges' input error!
         Please input dataframe with two columns!
         for example: TP53,EGFR
                      TP53,KRAS
                      EGFR,KRAS")
  }
  else if(r >=1 || r<=0)
  {
    stop("Third param 'r' input error!
         'r' must be in (0,1)!")
  }
  else if(core >100 || core<=0)
  {
    stop("Fourth param 'core' input error!
         'core' must be in (0,100]!")
  }
  options(scipen=200)
  #Set seeds list
  nodes <-nodes[order(nodes[,2], decreasing= T), ]
  seedcount=as.numeric(length(which(nodes[,2]==1)))
  topper=ceiling((nrow(nodes)-seedcount)*core*0.01)
  g <- graph_from_data_frame(d = edges,vertices = nodes,directed = F)
  Seeds=as.data.frame(matrix(nc=1,nr=vcount(g)))
  Seeds$V1=0
  rownames(Seeds) <- nodes[,1]
  Seeds[1:seedcount,1]=1
  result=matrix(nrow = vcount(g), ncol = seedcount)
  result<-as.data.frame(result)
  #Random walk with restart from each seed
  for(i in 1:seedcount)
  {
    Seeds[1:seedcount,1]=0
    Seeds[i,1]=1
    PTmatrix<- dRWR(g=g, normalise="laplacian",
                    setSeeds=Seeds, restart=r, parallel=FALSE)
    result[,i]=PTmatrix[,1]
  }
  colnames(result)=nodes[1:seedcount,1]
  rownames(result)=nodes[,1]
  result$RWRs=apply(result[,c(rep(1:seedcount,1))],1,sum,na.rm=T)
  result <- mutate(result,rn=row.names(result))
  temp<- result
  result2=as.data.frame(temp$rn)
  result2$RWRs=temp$RWRs
  #Export random walk score of all nodes
  write.table(result2,paste('RWR_',r,'_score.txt',sep=''),quote=F,
              sep="\t",row.names=F,col.names=c("name","RWRscore"))
  result$label=0
  result$label[1:seedcount]=1
  #Random walk result sorting
  result<- arrange(result,desc(RWRs))
  result_noseed<- result[result$label==0,]
  result_noseed<-as.data.frame(result_noseed$rn[1:topper])
  result_seed<- as.data.frame(result[result$label==1,seedcount+2])
  result_topten<-as.data.frame(union(result_seed[,1],
                                     result_noseed[,1]))
  colnames(result_topten)="V1"
  colnames(edges)=c("V1","V2")
  #Extract core network
  temp1<-merge(result_topten,edges,all.x=TRUE,sort=TRUE)
  temp2=edges
  temp2[,1]<-edges[,2]
  temp2[,2]<-edges[,1]
  temp3<-merge(result_topten,temp2,all.x=TRUE,sort=TRUE)
  temp4=temp3
  temp3[,1]<-temp4[,2]
  temp3[,2]<-temp4[,1]
  temp5<-rbind(temp1,temp3)
  temp6<-temp5[complete.cases(temp5),]
  coreNet<-temp6[!duplicated(temp6, fromLast=TRUE), ]
  #Overview of core network
  g_core<-graph_from_data_frame(coreNet, directed=FALSE)
  
  V(g_core)$color <- ifelse(V(g_core)$name %in% nodes[nodes[, 2] == 1, 1], "red", "blue")
  V(g_core)$size <- 10
  E(g_core)$width <- 2
  E(g_core)$color <- "gray"
  
  
  plot(g_core)
  #Export core network
  write.table(coreNet,paste('top',core,'%_CoreNet.txt',sep=''),
              quote=F,sep="\t",row.names=F,col.names=F)
}

#Import the node and edge files with given formats
nodes<-read.table("C:/nodes.txt",header=T,sep="\t")
edges<-read.table("C:/edges.txt",header=T,sep="\t")

#Call RWR function
RWRs.CN(nodes,edges)


####S4: Girvan–Newman (GN) algorithm for community module detection####
#GN algorithm was used to detect community structures and cluster functional modules from the networks.
#input:network.txt
#output:community_membership.csv

install.packages("igraph")
library(igraph)

edges <- read.table("C:/network.txt", sep = "\t", header = FALSE)
g <- graph_from_data_frame(edges, directed = FALSE)  

gn_communities <- cluster_edge_betweenness(g)

print(membership(gn_communities))  

V(g)$color <- membership(gn_communities)
plot(g)

plot(g, 
     layout = layout_with_fr(g), 
     vertex.size = 8,        
     vertex.label.cex = 0.8, 
     edge.width = 0.5,     
     main = "Girvan-Newman Community Detection"
)

cat("Number of communities:", length(gn_communities), "\n")

cat("Modularity:", modularity(gn_communities), "\n")

write.csv(
  data.frame(
    Node = names(membership(gn_communities)),
    Community = as.numeric(membership(gn_communities)) 
  ),
  file = "community_membership.csv", 
  row.names = FALSE
)


####S5: Univariate Cox regression analysis####
#Univariate Cox regression analysis was performed to screen prognostic genes associated with PCa BCR.
#input:hub_gene.txt
#output:uni-Cox.txt

hub_gene <- read.table("hub_gene.txt",header = T)
hub_gene <- as.matrix(hub_gene)

library(DESeq2)  
rld <- vst(dds, blind = T)  
expr_norm <- assay(rld)  
expr_for_cox <- expr_norm[hub_gene,]  
expr_for_cox_tumor <- expr_for_cox[,colnames(counts_tumor)]   
expr_for_cox_tumor_t<-t(expr_for_cox_tumor) 

surv_dat_cox_BCR <- read.table("BCR.txt",header = T)
surv_dat_cox_BCR <- column_to_rownames(surv_dat_cox_BCR,"sample")
surv_dat_cox <- surv_dat_cox_BCR[colnames(counts_tumor),] 
surv_dat_cox <- relocate(surv_dat_cox,BCR.time,.after = BCR)
colnames(surv_dat_cox) <- c("BCR","time") 
dat_cox <- cbind(surv_dat_cox,expr_for_cox_tumor_t) 

Cox_uni <- function(dat, gene_list){
  library(survival)
  uni_cox <- function(single_gene){
    formula <- as.formula(paste0('Surv(time, BCR)~',single_gene))
    cox <- coxph(formula, data = dat)
    sumCox <-summary(cox)
    if(sumCox$coefficients[,5]<0.05){
      report <- data.frame("Genes"=single_gene,
                           "HR"=sumCox$conf.int[,"exp(coef)"],
                           "CI95"=paste0(round(sumCox$conf.int[,3:4],2),collapse = "-"),
                           "pvalue"=sumCox$coefficients[,5]
      )
      report
    }
  }
  a <- lapply(gene_list,uni_cox)
  do.call(rbind,a)
}

cox_uni_results <- Cox_uni(dat = dat_cox, gene_list = hub_gene)
write.table(cox_uni_results, "uni-Cox.txt", sep = "\t", row.names = F, quote = F) 


####S6: Least Absolute Shrinkage and Selection Operator (LASSO)####
#LASSO regression was used to screen and optimize prognostic candidate genes while reducing dimensionality and avoiding overfitting.
#input:uni-Cox.txt
#output:figure and LASSO.txt

library(glmnet)

dat_cox_sur <- expr_for_cox_tumor[cox_uni_results$Genes,]   

dat_cox_2 <- dplyr::select(dat_cox,'BCR','time',rownames(dat_cox_sur))

cv_fit <- cv.glmnet(x=t(dat_cox_sur), y=dat_cox_2$BCR)
plot(cv_fit)

fit <- glmnet(x=t(dat_cox_sur), y=dat_cox_2$BCR)
plot(fit,xvar = "lambda")

coefficient <- coef(cv_fit, s = "lambda.min")  
Active.index <- which(as.numeric(coefficient) != 0)  
Active.coefficient <- as.numeric(coefficient)[Active.index]  
sig_gene_mult_cox <- sig_gene_mult_cox[-1]   
view(sig_gene_mult_cox)
write.table(sig_gene_mult_cox, "LASSO.txt", sep = "\t", row.names = F, quote = F) 




