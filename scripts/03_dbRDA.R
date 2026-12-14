# dbRDA analysis ----------------

##https://chiliubio.github.io/microeco_tutorial/explainable-class.html#trans_env-class

# loading library -----

library(ggplot2)
library(ape)
library(phyloseq)
library(dplyr)
library(MicrobiotaProcess)
library(file2meco)
library(vegan)
library(microbiome)
library(microeco)
library(ggpubr)
library(file2meco)


set.seed(123456789)

# Read ps2 -----
ps2 <- readRDS("data/phyloseq_objects/ps2.rds")
ps2

myshapes <- c(15, 16, 17, 18, 19,  8,  1,  0,  2,  3,  4,  5,  6,  9, 10, 11, 12, 13, 14)

## metadata specific colors ----
pretreat_colors_aLL <- c("TWW-C" = "darkgoldenrod", "CFMF-C"= "red",  "MFO3-C" = "blue", "O3-C" = "darkred", "NF-C" = "darkmagenta")
months_col <- c("July_2024" = "darkgrey", "Nov_2024" = "olivedrab", "April_2025" = "#FDE725", "July_2025" ="cyan")
year_col <-c ("Y2024"="blue4", "Y2025"="red")
durationWeeks_col <- c("6" = "darkgrey", "23" = "olivedrab", "43" = "#FDE725", "59" ="cyan") 
durationDays_col  <- c ("48"= "deepskyblue", "165"= "darkgreen", "304"= "#FB9A99", "416"= "peachpuff2") 

# filtering samples with physico-chemical data -----
## the physico-chemical data from the feed were used so took only one subsample from each timepoint from each column

ps2_rda<- subset_samples(ps2, PC1 == "Yes") 
ps2_rda <- prune_taxa(rowSums(otu_table(ps2_rda)) > 0, ps2_rda)
ps2_rda

### prev filtering at 10% 

otu_mat <- as(otu_table(ps2_rda), "matrix")
if (!taxa_are_rows(ps2_rda)) otu_mat <- t(otu_mat)
keep_taxa <- rowSums(otu_mat > 0) >= (0.10 * nsamples(ps2_rda))
ntaxa(ps2_rda)
ps2_filt <- prune_taxa(keep_taxa, ps2_rda)
ntaxa(ps2_rda)
ps2_filt


# dbRDA ------

## Rarefying

mtps2_sub <- phyloseq2meco(ps2_filt)
mtps2_sub
setdiff(rownames(mtps2_sub$otu_table), mtps2_sub$phylo_tree$tip.label) 
ape::is.rooted(mtps2_sub$phylo_tree) 
tmp <- trans_norm$new(dataset = mtps2_sub)
mt_rarefied <- tmp$norm(method = "rarefy")
mt_rarefied

## defining env data ------

env_vars <- c("DOC","SUVA", "DO")

t1 <- trans_env$new(
  dataset = mt_rarefied,env_cols = env_vars,complete_na = TRUE,
  standardize = TRUE)


# using Bray-curtis-distance for dbRDA ----

t1$cal_ordination(method = "dbRDA", use_measure = "bray")
t1$trans_ordination()
t1$plot_ordination(plot_color = "Columns")
t1$trans_ordination(adjust_arrow_length = TRUE, max_perc_env = 1.5)
t1$plot_ordination(plot_color = "Columns")
month_order <- c("July_2024","Nov_2024","April_2025","July_2025")
myshapes <- c(15, 16, 17, 18, 19, 8, 1, 0)

#?plot_ordination
dbrda_bray <- t1$plot_ordination(
  plot_color = "Columns",plot_shape = "Collection_month",plot_type = c("point", "ellipse"))
dbrda_bray

# reordering factor in plot data

dbrda_bray$data$Collection_month <- factor(
  dbrda_bray$data$Collection_month,levels = month_order)

## redefining label as per manuscript

labels_group <- group_labels <- c("TWW-C" = "TWW-C", "CFMF-C"= "CF+MF-C",
"MFO3-C"= "MF+O3-C", "O3-C" = "O3-C", "NF-C"  = "NF-C")


## plotting

p1 <- dbrda_bray +scale_color_manual(values = pretreat_colors_aLL,labels = labels_group,
    breaks = names(labels_group)) +scale_fill_manual(values = pretreat_colors_aLL,
    labels = labels_group,breaks = names(labels_group)) +
  scale_shape_manual( values = myshapes, breaks = month_order,limits = month_order,name = "Collection months"
  ) +ggtitle("Bray-Curtis Distance") +
  theme(axis.title.x = element_text(size = 20, face = "bold"),
    axis.title.y = element_text(size = 20, face = "bold"),
    axis.text.x  = element_text(size = 20, face = "bold"),
    axis.text.y  = element_text(size = 20, face = "bold"),
    legend.key.width  = unit(0.8, "cm"),
    legend.key.height = unit(0.8, "cm"),
    legend.text  = element_text(size = 20, face = "bold"),
    legend.title = element_text(size = 20, face = "bold"))

p1

t1$cal_ordination_envfit()
envfit_obj <- t1$res_ordination_envfit
envfit_table <- data.frame(
  Variable = names(envfit_obj$vectors$r),
  Axis1 = envfit_obj$vectors$arrows[,1],
  Axis2 = envfit_obj$vectors$arrows[,2],
  r = envfit_obj$vectors$r,
  r_squared = envfit_obj$vectors$r^2,
  p_value = envfit_obj$vectors$pvals)

envfit_table

write.csv(envfit_table, "results/dbRDA_envfit_results_DOC_SUV_DO_BRAY.csv", row.names = FALSE)


ggsave(filename = "results/dbRDA_bray_UV_SUV_DOC_BRAY.tiff",plot = p1,width = 9,height = 6,units = "in",dpi = 600,compression = "lzw",bg = "white")

# using wunifrac distance for dbRDA ----

library(GUniFrac)
mt_rarefied$cal_betadiv(unifrac = TRUE)
names(mt_rarefied$beta_diversity)
t1_wei <- trans_env$new(dataset = mt_rarefied,env_cols = env_vars,complete_na = TRUE,standardize = TRUE)
t1_wei$cal_ordination(method = "dbRDA", use_measure = "wei_unifrac")
t1_wei$trans_ordination()
t1_wei$plot_ordination(plot_color = "Columns")
t1_wei$trans_ordination(adjust_arrow_length = TRUE, max_perc_env = 1.5)
t1_wei$plot_ordination(plot_color = "Columns")
month_order <- c("July_2024","Nov_2024","April_2025","July_2025")
myshapes <- c(15, 16, 17, 18, 19, 8, 1, 0)

dbrda <- t1_wei$plot_ordination(plot_color = "Columns",plot_shape = "Collection_month",plot_type = c("point", "ellipse"))
dbrda

# reordering factor in plot data -------
dbrda$data$Collection_month <- factor(dbrda$data$Collection_month,levels = month_order)


p2 <- dbrda + scale_color_manual(values = pretreat_colors_aLL,labels = labels_group,
    breaks = names(labels_group)) + scale_fill_manual(values = pretreat_colors_aLL, labels = labels_group,
    breaks = names(labels_group)) +scale_shape_manual(values = myshapes,breaks = month_order,limits = month_order,name = "Collection months") +
  ggtitle("Weighted UniFrac Distance") +theme(
    axis.title.x = element_text(size = 20, face = "bold"),
    axis.title.y = element_text(size = 20, face = "bold"),
    axis.text.x  = element_text(size = 20, face = "bold"),
    axis.text.y  = element_text(size = 20, face = "bold"),
    legend.key.width  = unit(0.8, "cm"),
    legend.key.height = unit(0.8, "cm"),
    legend.text  = element_text(size = 20, face = "bold"),
    legend.title = element_text(size = 20, face = "bold"))

p2

t1_wei$cal_ordination_envfit()
envfit_obj <- t1_wei$res_ordination_envfit
envfit_table <- data.frame(
  Variable = names(envfit_obj$vectors$r),
  Axis1 = envfit_obj$vectors$arrows[,1],
  Axis2 = envfit_obj$vectors$arrows[,2],
  r = envfit_obj$vectors$r,
  r_squared = envfit_obj$vectors$r^2,
  p_value = envfit_obj$vectors$pvals
)

envfit_table

write.csv(envfit_table, "results/dbRDA_envfit_results_DOC_SUV_DO_WUNIFRAC.csv", row.names = FALSE)


ggsave(filename = "results/dbRDA_WUNIFRAC.tiff",
plot = p2,width = 9,height = 6,units = "in",dpi = 600,compression = "lzw",bg = "white")

#combineing plots

library(patchwork)
library(cowplot)
library(grid)


p1 <- p1 +theme(legend.position = "bottom",legend.box = "vertical") +guides(
colour = guide_legend(nrow = 1),shape  = guide_legend(nrow = 1),fill   = guide_legend(nrow = 1))

legend <- get_legend(p1)
p1_noleg <- p1 +theme(legend.position = "none")

p2_noleg <- p2 +theme(legend.position = "none")
  plots_row <- plot_grid(p1_noleg,p2_noleg,ncol = 2,align = "hv")

combined_dbrda <- plot_grid(plots_row,legend,ncol = 1,rel_heights = c(1, 0.14))
combined_dbrda

ggsave(filename = "results/Combined_dbrda.tiff",plot = combined_dbrda,width = 14,height = 8,units = "in",
  dpi = 600,compression = "lzw",bg = "white")


# dbRDA  ONLY for chemohet spps -------------

# ps_chemo was constructed using the taxa annotated as under “chemoheterotrophy” and “aerobic chemoheterotrophy” by FAPROTAX


ps_chemo <- readRDS("phyloseq_objects/ps_chemo.rds")
ps_chemo
ps_chemo_rda<- subset_samples(ps_chemo, PC1 == "Yes") 
ps_chemo_rda <- prune_taxa(rowSums(otu_table(ps_chemo_rda)) > 0, ps_chemo_rda)
ps_chemo_rda

### prev filtering 10% 

otu_mat <- as(otu_table(ps_chemo_rda), "matrix")
if (!taxa_are_rows(ps_chemo_rda)) otu_mat <- t(otu_mat)
keep_taxa <- rowSums(otu_mat > 0) >= (0.10 * nsamples(ps_chemo_rda))
ntaxa(ps_chemo_rda)
ps_chemo_filt <- prune_taxa(keep_taxa, ps_chemo_rda)
ntaxa(ps_chemo_rda)
ps_chemo_filt

# dbRDA for potential chemoheterotrphs ----

## Rarefy 

mtps2_sub_chemo <- phyloseq2meco(ps_chemo_filt)
mtps2_sub_chemo
setdiff(rownames(mtps2_sub_chemo$otu_table), mtps2_sub_chemo$phylo_tree$tip.label) #check otuids match tree tips correctly..answer should be character (0)
ape::is.rooted(mtps2_sub_chemo$phylo_tree) 

tmp <- trans_norm$new(dataset = mtps2_sub_chemo)
mt_rarefied_chemo <- tmp$norm(method = "rarefy")
mt_rarefied_chemo

## define env data ------
env_vars <- c("DOC","SUVA", "DO")
t1_chemo <- trans_env$new(dataset = mt_rarefied_chemo,env_cols = env_vars,
complete_na = TRUE, standardize = TRUE)


# using bray-curtis distance for dbRDA

t1_chemo$cal_ordination(method = "dbRDA", use_measure = "bray")
t1_chemo$trans_ordination()
t1_chemo$plot_ordination(plot_color = "Columns")
t1_chemo$trans_ordination(adjust_arrow_length = TRUE, max_perc_env = 1.5)
t1_chemo$plot_ordination(plot_color = "Columns")
month_order <- c("July_2024","Nov_2024","April_2025","July_2025")
myshapes <- c(15, 16, 17, 18, 19, 8, 1, 0)


dbrda_bray <- t1_chemo$plot_ordination(plot_color = "Columns",plot_shape = "Collection_month",
plot_type = c("point", "ellipse"))
dbrda_bray

# reordering factor in plot data

dbrda_bray$data$Collection_month <- factor(dbrda_bray$data$Collection_month, levels = month_order)

labels_group <- group_labels <- c("TWW-C" = "TWW-C", "CFMF-C"= "CF+MF-C","MFO3-C"= "MF+O3-C", "O3-C" = "O3-C", "NF-C"  = "NF-C")

p1 <- dbrda_bray +scale_color_manual(values = pretreat_colors_aLL,labels = labels_group,
    breaks = names(labels_group)) +scale_fill_manual(values = pretreat_colors_aLL,labels = labels_group,
    breaks = names(labels_group)) + scale_shape_manual(values = myshapes,
    breaks = month_order,limits = month_order,name = "Collection months") +
  ggtitle("Bray-Curtis Distance") +theme(axis.title.x = element_text(size = 20, face = "bold"),
    axis.title.y = element_text(size = 20, face = "bold"),
    axis.text.x  = element_text(size = 20, face = "bold"),
    axis.text.y  = element_text(size = 20, face = "bold"),
    legend.key.width  = unit(0.8, "cm"),
    legend.key.height = unit(0.8, "cm"),
    legend.text  = element_text(size = 20, face = "bold"),
    legend.title = element_text(size = 20, face = "bold"))

p1

t1_chemo$cal_ordination_envfit()
envfit_obj <- t1_chemo$res_ordination_envfit
envfit_table <- data.frame(Variable = names(envfit_obj$vectors$r),
  Axis1 = envfit_obj$vectors$arrows[,1],
  Axis2 = envfit_obj$vectors$arrows[,2],
  r = envfit_obj$vectors$r,
  r_squared = envfit_obj$vectors$r^2,
  p_value = envfit_obj$vectors$pvals)
envfit_table

write.csv(envfit_table, "results/dbRDA_envfit_results_DOC_SUV_do_BRAY_chemoheterotrphs.csv", row.names = FALSE)


ggsave(filename = "results/dbRDA_bray_UV_SUV_DOC_BRAY_CHEMOHET.tiff",plot = p1,width = 9,height = 6,units = "in",dpi = 600,compression = "lzw",bg = "white")


# using wunifrac distance for dbRDA

library(GUniFrac)
mt_rarefied_chemo$cal_betadiv(unifrac = TRUE)
names(mt_rarefied_chemo$beta_diversity)

t1_wei_chemo <- trans_env$new(dataset = mt_rarefied_chemo,env_cols = env_vars,complete_na = TRUE,standardize = TRUE)
t1_wei_chemo$cal_ordination(method = "dbRDA", use_measure = "wei_unifrac")
t1_wei_chemo$trans_ordination()
t1_wei_chemo$plot_ordination(plot_color = "Columns")
t1_wei_chemo$trans_ordination(adjust_arrow_length = TRUE, max_perc_env = 1.5)
t1_wei_chemo$plot_ordination(plot_color = "Columns")

month_order <- c("July_2024","Nov_2024","April_2025","July_2025")

myshapes <- c(15, 16, 17, 18, 19, 8, 1, 0)

dbrda <- t1_wei_chemo$plot_ordination(plot_color = "Columns",plot_shape = "Collection_month",plot_type = c("point", "ellipse"))
dbrda

# reordering factor in plot data
dbrda$data$Collection_month <- factor(dbrda$data$Collection_month,levels = month_order)


p2 <- dbrda + scale_color_manual(values = pretreat_colors_aLL,labels = labels_group,
breaks = names(labels_group) ) +scale_fill_manual(values = pretreat_colors_aLL,
labels = labels_group,breaks = names(labels_group)) +scale_shape_manual(
values = myshapes,breaks = month_order,
limits = month_order,
name = "Collection months") +ggtitle("Weighted UniFrac Distance") +
theme(
    axis.title.x = element_text(size = 20, face = "bold"),
    axis.title.y = element_text(size = 20, face = "bold"),
    axis.text.x  = element_text(size = 20, face = "bold"),
    axis.text.y  = element_text(size = 20, face = "bold"),
    legend.key.width  = unit(0.8, "cm"),
    legend.key.height = unit(0.8, "cm"),
    legend.text  = element_text(size = 20, face = "bold"),
    legend.title = element_text(size = 20, face = "bold"))

p2

t1_wei_chemo$cal_ordination_envfit()
envfit_obj <- t1_wei_chemo$res_ordination_envfit
envfit_table <- data.frame(
  Variable = names(envfit_obj$vectors$r),
  Axis1 = envfit_obj$vectors$arrows[,1],
  Axis2 = envfit_obj$vectors$arrows[,2],
  r = envfit_obj$vectors$r,
  r_squared = envfit_obj$vectors$r^2,
  p_value = envfit_obj$vectors$pvals)
envfit_table

write.csv(envfit_table, "results/dbRDA_envfit_results_DOC_SUV_do_WUNIFRAC_CHEMPOHET.csv", row.names = FALSE)


ggsave(filename = "results/dbRDA_bray_UV_SUV_DOC_WUNIFRAC_CHEMPHET.tiff",plot = p2,width = 9,height = 6,units = "in",dpi = 600,compression = "lzw",bg = "white")

#combined plots

library(patchwork)
library(cowplot)
library(grid)


p1 <- p1 + theme(legend.position = "bottom",legend.box = "vertical") +
  guides(colour = guide_legend(nrow = 1),shape  = guide_legend(nrow = 1),fill   = guide_legend(nrow = 1))

legend <- get_legend(p1)
p1_noleg <- p1 +theme(legend.position = "none")

p2_noleg <- p2 +theme(legend.position = "none")
plots_row <- plot_grid(p1_noleg,p2_noleg,ncol = 2,align = "hv")

combined_dbrda <- plot_grid(plots_row,legend,ncol = 1,rel_heights = c(1, 0.14))
combined_dbrda

ggsave(filename = "results/figs/dbRDA/Combined_dbrda081226_CHEMOHET.tiff",plot = combined_dbrda,width = 14,height = 8,units = "in",dpi = 600,compression = "lzw",bg = "white")



