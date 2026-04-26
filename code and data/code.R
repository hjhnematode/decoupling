######"Decoupling of top-down and bottom-up controls in rhizosphere micro-food webs under urban PAH contamination"



rm(list=ls())


####  networks
rel_abundance <- read.csv("HYR-ASV.csv", header = T, row.names = 1)#Import ASV data,the HYR group as an example.
mean_rel_abundance <- rowMeans(rel_abundance)
low_rel_abundance_otu <- rownames(rel_abundance )[mean_rel_abundance <= 0.001]
otu_table_filtered <- rel_abundance [!(rownames(rel_abundance ) %in% low_rel_abundance_otu), ]
freq <- apply(otu_table_filtered, 1, function(x) sum(x > 0) / length(x))
otu_table_filt <- otu_table_filtered[freq >= 3/5, ]
write.csv(otu_table_filt, 'HYR-ASV_filt.csv')

library(WGCNA)
library(psych)
library(igraph)

cor <- corAndPvalue(t(otu_table_filt), use = "p", method = 'pearson')
r <- cor$cor
p <- cor$p
r[p > 0.01 | abs(r) < 0.8] <- 0
diag(r)<-0
r[is.na(r)]<-0
g <- graph_from_adjacency_matrix(r, mode = "undirected", weighted = TRUE, diag = FALSE)
g <- delete_vertices(g, names(degree(g)[degree(g) == 0])) 


E(g)$correlation <- E(g)$weight  
E(g)$corr <- ifelse(E(g)$correlation > 0, "Positive", "Negative")  
E(g)$weight <- abs(E(g)$weight)

tax <- read.csv('taxa.csv', row.names = 1, header = T)
tax <- tax[as.character(V(g)$name), ]  
V(g)$Kingdom <- tax$Kingdom
V(g)$Phylum <- tax$Phylum
V(g)$Class <- tax$Class
V(g)$Order <- tax$Order
V(g)$Family <- tax$Family
V(g)$Genus <- tax$Genus
V(g)$Species <- tax$Species
V(g)$bfn <- tax$bfn

node_list <- data.frame(
  label = names(V(g)),
  kingdom = V(g)$Kingdom,
  phylum = V(g)$Phylum,
  class = V(g)$Class,
  order = V(g)$Order,
  family = V(g)$Family,
  genus = V(g)$Genus,
  species = V(g)$Species,
  bfn <- V(g)$bfn
)
write.csv(node_list, 'HYR_network.node_list.csv')

edge <- data.frame(as_edgelist(g))  
edge_list <- data.frame(
  source = edge[[1]],              
  target = edge[[2]],               
  weight = E(g)$weight,             
  correlation = E(g)$correlation,  
  corr = E(g)$corr                  
)
write.csv(edge_list, 'HYR_network.edge_list.csv', row.names = FALSE)  
write_graph(g, 'HYR.graphml', format = 'graphml')

nodes_num <- length(V(g))  
edges_num <- length(E(g))  
positive_cor_num <- sum(E(g)$correlation > 0)  
negative_cor_num <- sum(E(g)$correlation < 0)  
average_degree <- mean(degree(g))  
E(g)$weight <- abs(E(g)$weight)  
average_path_length <- mean_distance(g, directed = FALSE, weights = E(g)$weight)
network_diameter <- diameter(g, directed = FALSE, weights = E(g)$weight)
network_density <- edge_density(g)
clustering_coefficient <- transitivity(g)

network_parameter <- data.frame(
  nodes_num = nodes_num,
  edges_num = edges_num,
  positive_cor_num = positive_cor_num,
  negative_cor_num = negative_cor_num,
  average_degree = average_degree,
  average_path_length = average_path_length,
  network_diameter = network_diameter,
  network_density = network_density,
  clustering_coefficient = clustering_coefficient
)
write.csv(network_parameter, 'HYR_network_parameter.csv', row.names = FALSE)  




####  Fig.4a,c,d  Biotic association networks  
library("phyloseq")
library("ggClusterNet")
library("tidyverse")
library("WGCNA")
library("igraph")
library("Matrix")
library("vegan")
library("magrittr")
library("reticulate")
library("SpiecEasi")
library("ggstatsplot")
library("qcmi")
library("dplyr")
#Filtered environmental ecological association classification, based on selected environmental differences
env<-read.csv("env-HYR.csv",header = T, row.names = 1)
otu<-read.csv("HYR-ASV.csv",header = T, row.names = 1)
read.csv("HYR_network.edge_list.csv") %>%
  select(-weight, -corr) %>%
  rename(weight = correlation) %>%
  write.csv("HYR_network.edge_list_modified.csv", row.names = FALSE)
edge<-read.csv("HYR_network.edge_list_modified.csv",header = T)
#Evaluate whether the paired abundances are related to the environmental variables. If so, this correlation is accordingly classified as an environmental selection.
library(Hmisc)
plot(varclus(as.matrix(env) ))

result_PAHs= assigned_process(link_table_row=edge, OTUabd=otu, p=0.05 , data= env['PAHs'],cutoff=0, method="ef")
result_pH= assigned_process(link_table_row=edge, OTUabd=otu, p=0.05 , data= env['pH'],cutoff=0, method="ef")
result_TN= assigned_process(link_table_row=edge, OTUabd=otu, p=0.05 , data= env['TN'],cutoff=0, method="ef")
result_SOC= assigned_process(link_table_row=edge, OTUabd=otu, p=0.05 , data= env['SOC'],cutoff=0, method="ef")
result_SWC= assigned_process(link_table_row=edge, OTUabd=otu, p=0.05 , data= env['SWC'],cutoff=0, method="ef")
#write.csv(result_pH,"result_pH.csv")
#Filter out the microbial associations related to space or environment, and the remaining ones will be classified as biological associations.。
total_link=row.names(edge)
ef_link=union(as.character(row.names(result_PAHs)),as.character(row.names(result_pH)))
ef_link=union(ef_link,as.character(row.names(result_TN)))
ef_link=union(ef_link,as.character(row.names(result_SOC)))
ef_link=union(ef_link,as.character(row.names(result_SWC)))

bi_link=setdiff(total_link,ef_link)

efedge=edge[ef_link,]
write.csv(efedge,"HYR_ef_edge.csv")
length(row.names(efedge))

biedge=edge[bi_link,]
write.csv(biedge,"HYR_bi_edge.csv")
#Convert the biological associations into the igraph format and assign weight associations.
ig.bi=graph_from_edgelist(as.matrix(biedge[,1:2]) , directed = FALSE)
ig.bi=set_edge_attr(ig.bi, 'weight', index = E(ig.bi),  as.numeric(biedge[,3]) )

#Quantification of the associations (including both positive and negative correlations) of microorganisms at the community level
result_bi= qcmi(igraph= ig.bi, OTU= otu, pers.cutoff=0)
int<-data.frame(result_bi$interaction.neg,result_bi$interaction.pos)
write.csv(int,"HYR_bi_QCMI.csv")





#### Fig.4b keystone nodes 
library(ggplot2)
library(reshape2)
edge <- read.csv("HYR_bi_edge.csv", header = TRUE, row.names = 1)#Import the edge file obtained by the biological association network
#The edge file is converted into an association matrix
igraph <- graph_from_data_frame(edge[,1:2], directed = FALSE)
adjacency_unweight <- as_adjacency_matrix(igraph, type = "both", sparse = FALSE, attr = NULL)
#computational node
V(igraph)$degree <- degree(igraph)
set.seed(123)
V(igraph)$modularity <- membership(cluster_fast_greedy(igraph))
#integrated data
nodes_list <- data.frame(
  nodes_id = V(igraph)$name, 
  degree = V(igraph)$degree, 
  modularity = V(igraph)$modularity
)
head(nodes_list) 
#Calculate within-module connectivity (Zi) and among-module connectivity (Pi)
source('Zi_Pi.r')
row.names(nodes_list)<-nodes_list$nodes_id
nodes_list<-nodes_list[-1]

zi_pi <- zi.pi(nodes_list, adjacency_unweight, degree = 'degree', modularity_class = 'modularity')
head(zi_pi)
write.csv(zi_pi, 'HYR_zi_pi.csv')

zi_pi <- na.omit(zi_pi)   # remove NA
zi_pi[which(zi_pi$within_module_connectivities < 2.5 & zi_pi$among_module_connectivities < 0.62),'type'] <- 'Peripherals'
zi_pi[which(zi_pi$within_module_connectivities < 2.5 & zi_pi$among_module_connectivities > 0.62),'type'] <- 'Connectors'
zi_pi[which(zi_pi$within_module_connectivities > 2.5 & zi_pi$among_module_connectivities < 0.62),'type'] <- 'Module hubs'
zi_pi[which(zi_pi$within_module_connectivities > 2.5 & zi_pi$among_module_connectivities > 0.62),'type'] <- 'Network hubs'

p <-ggplot(zi_pi, aes(among_module_connectivities, within_module_connectivities)) +
  geom_point(aes(color = type), alpha = 1, size = 2) +
  scale_color_manual(values = c('gray','red','blue','purple'), 
                     limits = c('Peripherals', 'Connectors', 'Module hubs', 'Network hubs'))+
  theme_bw(base_size = 14) +
  labs(x = 'Among-module connectivities', y = 'Within-module connectivities', color = '') +
  geom_vline(xintercept = 0.62) +
  geom_hline(yintercept = 2.5)+
  theme(
    legend.position = "none", 
    axis.text = element_text(size = 14,face = "bold"), 
    axis.title = element_text(size = 14,face = "bold"), 
    legend.title = element_blank(), legend.text = element_text(size = 12,face = "bold"),
    legend.key.size = unit(0.7, "cm"),
    legend.spacing.x = unit(0.7, "cm"),
    aspect.ratio = 1)



####Fig.3c,d  PCoA
library(vegan) 
library(tidyverse) 
library(ggalt) 
library(car)
library(ggforce) 
library(ggpubr) 
library(patchwork)
library(ggsci)

otu <- read.csv("ASV.csv", row.names = 1, header = TRUE)#Import ASV data
map <- read.csv("Group.csv",header = TRUE)#Import group data
colnames(map)[1] <- "ID" 
row.names(map) <- map$ID 
idx <- rownames(map) %in% colnames(otu) 
map1 <- map[idx,]
otu <- otu[, rownames(map1)]
bray_curtis <- vegan::vegdist(t(otu), method = "bray", na.rm = TRUE)
ado <- adonis2(bray_curtis ~ map1$Group, permutations = 999, method = "bray")
R2_value <- round(as.data.frame(ado[1, 3]), 3)
p_v_value <- as.data.frame(ado[1, 5])
title <- paste("Adonis:R^2 = ", R2_value, " P_value = ", p_v_value, sep = "")
pcoa <- cmdscale(bray_curtis, k = 2, eig = TRUE) 
points <- as.data.frame(pcoa$points) %>% dplyr::rename(x = "V1", y = "V2") 
eig <- pcoa$eig
points <- cbind(points, map1[match(rownames(points), map1$ID),])
n <- 0.85
points$Group <- factor(points$Group, levels = levels_order)

p <- ggplot(points, aes(x = x, y = y, fill = Group, shape = Group)) + 
  geom_point(alpha = 1, size = 2) + 
  scale_shape_manual(values = shapes) +  
  scale_fill_npg() +
  labs(x = paste("PCoA 1 (", format(100 * eig[1] / sum(eig), digits = 4), "%)", sep = ""),
       y = paste("PCoA 2 (", format(100 * eig[2] / sum(eig), digits = 4), "%)", sep = ""), title = title) +
  geom_mark_ellipse(
    aes(fill = Group, color = Group), 
    alpha = 0.3,  
    linetype = 1, 
    size = 0.1  
  ) +
  theme_bw() +
  theme(
    text = element_text(face = "bold", color = "black"),
    axis.title.y = element_text(size = 18, face = "bold", color = "black"),
    axis.title.x = element_text(size = 18, face = "bold", color = "black"),
    axis.ticks = element_line(color = "black"),
    legend.position = "none",
    aspect.ratio = 1) + 
  theme( axis.text = element_text(color = "black", size = 14, face = "bold"))




####Fig.4g  Generalists and specialists distinguished by niche breadth   
#Screening of specialists and generalists
library(vegan)
generalists_specialists_partion <- function(tab, perm.n = 1000){
  tab <- tab[, colSums(tab) > 0]
  niche_caculate <- function(mat){
    niche_value <- c()
    for(i in 1:ncol(mat)){
      P <- mat[,i] / sum(mat[,i])
      niche_value[i] <- 1/sum(P^2)
    }
    names(niche_value) <- colnames(mat)
    mat <- na.omit(mat)
    return((niche_value))
  }
  obs_niche <- niche_caculate(tab)
  
  occurence <- apply(ceiling(tab/max(rowSums(tab))), 2, sum)/dim(tab)[2]
  
  mean_rela_abund <- apply(tab/max(rowSums(tab)), 2, mean)
  
  all_simulate_mat <- matrix(ncol=dim(tab)[2],nrow=perm.n)
  
  for(i in 1:perm.n){
    sim_tab <- permatswap(tab, times = 1)$perm[[1]]
    all_simulate_mat[i, ] <- niche_caculate(sim_tab)
    cat(i/perm.n*100, "\r")
  }
  colnames(all_simulate_mat)<-colnames(tab)
  all_simulate_mat <- as.data.frame(all_simulate_mat)
  mean_niche <- apply(all_simulate_mat, 2, mean)
  confidence_interval <-apply(all_simulate_mat,2,
                              function(x){quantile(x, na.rm = T, probs=c(0.025, 0.975))})
  Sign <- ifelse(obs_niche > confidence_interval[2, ], 'Generalist', 
                 ifelse(obs_niche < confidence_interval[1, ], 'Specialist', 
                        'Others'))
  
  stats <- data.frame(niche_value = obs_niche, 
                      mean_niche = mean_niche,
                      lowCI=confidence_interval[1,],
                      uppCI=confidence_interval[2,],
                      Sign = Sign,
                      occurence = occurence,
                      mean_rela_abund)
  return((stats))
}
#Community construction analysis
library(ggplot2)
dt <- read.csv("CSV-absolut.csv",  row.names = 1, header = T)
dt <- t(dt)
res.stats <- generalists_specialists_partion(dt, perm.n = 1000)

write.table(res.stats, file = 'zniche.stat_CSV.xls', row.names = T, sep = '\t', quote = FALSE, na = '')
fig<-ggplot(res.stats, aes(log(mean_rela_abund), niche_value)) + geom_point(aes(color = Sign))
ggsave("CSV.tiff", plot =fig, width = 5, height = 5, dpi = 300, bg = "white")





####Fig.5b The contribution of environmental factors to microbial community construction was calculated.
library(rdacca.hp)
r<-rdacca.hp(t(otu),env,method="RDA",type="adjR2")
plot(r)




####Fig.5c,d,e multigroup-SEM
library(piecewiseSEM)

rm(list = ls()) 
library(piecewiseSEM)
a <- read.csv("SEM.csv")
a$Rhizosphere<-factor(a$Rhizosphere)

mod <- psem(
  lm(OP_N~PPI,data = a),
  lm(Ba_N~OP_N,data = a),
  lm(Fu_N~OP_N,data = a),
  lm(Association_B~Ba_N+OP_N+PEPI,data = a),
  lm(Association_F~Fu_N+OP_N+PEPI,data = a),
  lm(Association_MFW~Association_B+Association_F+OP_N,data =a),
  data = a)
multigroup(mod,group='Rhizosphere')
summary(mod)
fisherC(mod) 
AIC(mod)
plot(mod)




####Fig.S5 TITAN
library(TITAN2)
#Import the ASV table
#ASVs with an occurrence rate of less than 3 in all samples are deleted.
otu<-read.table("clipboard",header = T)
freq <- apply(otu_table, 1, function(x) sum(x > 0) / length(x))
otu<- otu_table[freq >= 3/5, ]
#Import the environment table
env<-read.csv("clipboard.csv", header = T, row.names = 1)
#run module
glades.titan2 <- titan(env, t(otu),
                       minSplt = 5, numPerm = 250, boot = TRUE, nBoot = 500, imax = FALSE,
                       ivTot = FALSE, pur.cut = 0.85, rel.cut = 0.85, ncpus = 1, memory = FALSE
)
p<-plot_taxa_ridges(glades.titan2, ytxt.sz=0.5)





####Fig.S6 LEfSe 
rm(list = ls())
library(microeco) # Microbial Community Ecology Data Analysis
library(ggplot2) 
library(magrittr) 
otu <- read.csv("ASV.csv", header = T, row.names = 1)
sample <- read.csv("sample.csv", header = T, row.names = 1)
sample$sample <- rownames(sample)
tax <- read.csv('tax.csv', row.names = 1, header = T)
tax %<>% tidy_taxonomy
df <- microtable$new(sample_table = sample,
                     otu_table = otu, 
                     tax_table = tax,
                     auto_tidy = F)
df

lefse <- trans_diff$new(dataset = df, 
                        method = "lefse",
                        group = "group")
p1<-lefse$plot_diff_bar(threshold = 4,
                        width = 0.8,
                        group_order = c("HYR", "HYB", "BGR","BGB", "TMR", "TMB"))
p2<-lefse$plot_diff_abund(use_number = 1:10,
                          group_order = c("HYR", "HYB", "BGR","BGB", "TMR", "TMB"),
                          add_sig = T)
p3<-lefse$plot_diff_cladogram(use_taxa_num = 60,
                              use_feature_num = 40, 
                              clade_label_level = 5, 
                              group_order = c("HYR", "HYB", "BGR","BGB", "TMR", "TMB"),
                              color = RColorBrewer::brewer.pal(8, "Dark2"),
                              filter_taxa = 0.0001,
                              select_show_labels = NULL,
                              only_select_show = FALSE,
                              sep = "|",
                              branch_size = 0.5,
                              alpha = 0.2, 
                              clade_label_size = 1.5)
