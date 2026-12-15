# Diversity analysis for putative chemoheterotrophs

# loading libraries ----

library(ggplot2)
library(phyloseq)
library(microbiome)
library(dplyr)
library(ggtree)
library(ggtreeExtra)
library(treeio)
library(tidytree)
library(ggnewscale)
library(stringr)
library(MicrobiotaProcess)
library(magrittr)
library(patchwork)
library(cowplot)
library(grid)
library(readr)

set.seed(123456789)

myshapes <- c(15, 16, 17, 18, 19,  8,  1,  0,  2,  3,  4,  5,  6,  9, 10, 11, 12, 13, 14)

## metadata specific colors ----

pretreat_colors_aLL <- c("TWW-C" = "darkgoldenrod", "CFMF-C"= "red",  "MFO3-C" = "blue", "O3-C" = "darkred", "NF-C" = "darkmagenta")
months_col <- c("July_2024" = "darkgrey", "Nov_2024" = "olivedrab", "April_2025" = "#FDE725", "July_2025" ="cyan")
year_col <-c ("Y2024"="blue4", "Y2025"="red")
durationWeeks_col <- c("6" = "darkgrey", "23" = "olivedrab", "43" = "#FDE725", "59" ="cyan") 
durationDays_col  <- c ("48"= "deepskyblue", "165"= "darkgreen", "304"= "#FB9A99", "416"= "peachpuff2") 

# Read phyloseq ps2 -----

ps2 <- readRDS("data/phyloseq_objects/ps2.rds")


# saving OTU table for inout to faprotax

otu <- as(otu_table(ps2), "matrix")
if (!taxa_are_rows(ps2)) {otu <- t(otu)}

# taxonomy table
tax <- as.data.frame(phyloseq::tax_table(ps2))

# create taxonomy string
taxonomy <- apply(tax, 1, function(x) {paste(x[!is.na(x) & x != ""],collapse = "; ")})

# FAPROTAX input
fap_input <- data.frame(taxonomy = taxonomy,otu,check.names = FALSE)

write.table(fap_input,"faprotax_input_from_ps2.tsv",sep = "\t",quote = FALSE,row.names = FALSE)

dim(fap_input)
species_ps2 <- unique(as.character(phyloseq::tax_table(ps2)[,"Species"]))
length(species_ps2)
sum(!is.na(species_ps2))

# FAPROTAX file COLUMNS ------------

## Uses results from faprotax analysis with first column contanining functions

func <- read.delim("faprotax_output.tsv",check.names = FALSE)
rownames(func) <- func$group
func <- func[, -1]

# metadata

sampleData <- read.table("metadata.txt",header = TRUE, row.names = 1,sep = "\t",stringsAsFactors = FALSE)
func <- func[, rownames(sampleData)]
func <- func[rowSums(func) > 0, ]
# relative abundance
func.rel <- sweep(as.matrix(func),2,colSums(func),"/")
colSums(func.rel)


# Selecting specific functions -----------
## another output from FAPROTAX analysis, in which first column is taxonomy and all other columns are functions. 0 means no assigned specific function, while 1 means assigned.

foa <- read.delim("otu_association.tsv",comment.char = "#",check.names = FALSE,stringsAsFactors = FALSE)

# calculating relative abundance

ps1RA <- transform_sample_counts(ps2,function(x) x / sum(x))

# aggregating at species level

glom <- tax_glom(ps1RA,taxrank = "Species")
df_melt_all <- psmelt(glom)
otu_ra <- as(otu_table(ps1RA),"matrix")
sample_sums <- colSums(otu_ra)
summary(sample_sums)

## Selecting putative Chemoheterotrophic spps -----------------

C_cycling_functions <- c("chemoheterotrophy", "aerobic_chemoheterotrophy")
deg_rows <- rowSums(foa[, C_cycling_functions] == 1) > 0
deg_taxa <- foa[deg_rows, ]
species_list <- sapply(strsplit(deg_taxa$record, ";"),function(x) trimws(tail(x, 1)))
species_list <- sort(unique(species_list))
cat("Number of C cycling species:",length(species_list),"\n")

df_deg <- df_melt_all %>%filter(Species %in% species_list)
write.table(df_deg,"results/tables/C_cycling_species.tsv",sep = "\t",quote = FALSE,row.names = FALSE)

# beta diversuty for CH species only
ps2
ps_chemo <- prune_taxa(taxa_names(ps2) %in%taxa_names(ps2)[
phyloseq::tax_table(ps2)[,"Species"] %in% species_list],ps2)

ps_chemo
saveRDS(ps_chemo,"phyloseq_objects/ps_chemo.rds")
#ps_chemo <- readRDS("phyloseq_objects/ps_chemo.rds")

library(MicrobiotaProcess)
mpse_chemo<- as.MPSE(ps_chemo)
mpse_chemo_filt <- mpse_chemo %>% mp_filter_taxa(.abundance = Abundance, min.prop = 0.1) # 10% prevalence
mpse_chemo_filt
mpse_chemo_filt <- mpse_chemo_filt %>% mp_filter_taxa(.abundance = Abundance, min.abun = 1)
mpse_chemo_filt


mpse_chemo_filt_bray <- mpse_chemo_filt
mpse_chemo_filt_bray  %<>% mp_decostand(.abundance = Abundance, method = "hellinger")
mpse_chemo_filt_bray %<>%mp_cal_dist(.abundance = hellinger, distmethod = "bray")
mpse_chemo_filt_bray  %<>%mp_cal_pcoa(.abundance = hellinger, distmethod = "bray")
mpse_chemo_filt_wunifrac <- mpse_chemo_filt
mpse_chemo_filt_wunifrac  %<>% mp_decostand(.abundance = Abundance, method = "total")
mpse_chemo_filt_wunifrac %<>%mp_cal_dist(.abundance = total, distmethod = "wunifrac")
mpse_chemo_filt_wunifrac  %<>%mp_cal_pcoa(.abundance = total, distmethod = "wunifrac")


mpse_chemo_filt_bray$Columns <- factor(mpse_chemo_filt_bray$Columns,levels = c("TWW-C", "CFMF-C","O3-C", "MFO3-C", "NF-C"))
mpse_chemo_filt_wunifrac$Columns <- factor(mpse_chemo_filt_wunifrac$Columns,levels = c("TWW-C", "CFMF-C","O3-C", "MFO3-C", "NF-C"))

mpse_chemo_filt_bray$Collection_month <- factor(mpse_chemo_filt_bray$Collection_month,levels = c( "July_2024", "Nov_2024",  "April_2025",  "July_2025"))
mpse_chemo_filt_wunifrac$Collection_month <- factor(mpse_chemo_filt_wunifrac$Collection_month,levels = c("July_2024", "Nov_2024",  "April_2025",  "July_2025"))


labels_group <- group_labels <- c("TWW-C" = "TWW-C", "CFMF-C"= "CF+MF-C","MFO3-C"= "MF+O3-C", "O3-C" = "O3-C", "NF-C"  = "NF-C")

p1 <- mpse_chemo_filt_bray %>%mp_plot_ord(.ord = pcoa,.group = Columns, .starshape = Collection_month,.color = Columns, ellipse = TRUE,show.side = FALSE,show.adonis = FALSE,show.legend = TRUE
  )  + scale_starshape_manual(
values = c("July_2024"  = 13,"Nov_2024"   = 15,"April_2025" = 11,"July_2025"  = 12)) +
scale_color_manual(values = pretreat_colors_aLL ,labels = labels_group) + scale_fill_manual(values = pretreat_colors_aLL ,labels = labels_group) +
scale_size_continuous(range = c(1, 3),guide = guide_legend(override.aes = list(starshape = 10))) +
geom_text( aes(label = Sample),size = 2.5,vjust = -0.3,fontface = "bold",check_overlap = TRUE) +
ggtitle("Bray-Curtis Distance") +guides(fill = "none", color = guide_legend(title = "Columns",order = 1,nrow = 1,
byrow = TRUE),starshape = guide_legend(title = "Collection months",order = 2,nrow = 1,byrow = TRUE
)) +theme(axis.title.x = element_text(size = 18, face = "bold"),
axis.title.y = element_text(size = 18, face = "bold"),
axis.text.x = element_text(size = 16, face = "bold"),
axis.text.y = element_text(size = 16, face = "bold"),
legend.position = "bottom",legend.box = "vertical",legend.text = element_text(
size = 18,face = "bold"),legend.title = element_text(size = 18,face = "bold"),
legend.key.width = unit(1.0, "cm"),legend.key.height = unit(1.0, "cm"),
plot.title = element_text(size = 20,face = "bold",hjust = 0.5))
p1

p2 <- mpse_chemo_filt_wunifrac %>%mp_plot_ord(.ord = pcoa,.group = Columns, .starshape = Collection_month,.color = Columns,ellipse = TRUE,show.side = FALSE,
show.adonis = FALSE,show.legend = TRUE) + 
scale_starshape_manual(values = c("July_2024"  = 13,"Nov_2024"   = 15,"April_2025" = 11,"July_2025"  = 12)) +
scale_color_manual(values = pretreat_colors_aLL ,labels = labels_group) +
scale_fill_manual(values = pretreat_colors_aLL ,labels = labels_group) +
scale_size_continuous( range = c(1, 3),guide = guide_legend(override.aes = list(starshape = 10))) +
geom_text( aes(label = Sample),size = 2.5,vjust = -0.3,
fontface = "bold",check_overlap = TRUE) +ggtitle("Weighted UniFrac Distance") +guides(
fill = "none",color = guide_legend(title = "Columns",order = 1,
nrow = 1,byrow = TRUE),starshape = guide_legend(title = "Collection months",order = 2,nrow = 1,byrow = TRUE)) +
theme(axis.title.x = element_text(size = 18, face = "bold"),
axis.title.y = element_text(size = 18, face = "bold"),
axis.text.x = element_text(size = 16, face = "bold"),
axis.text.y = element_text(size = 16, face = "bold"),
legend.position = "bottom",legend.box = "vertical",
legend.text = element_text(size = 18,face = "bold"),legend.title = element_text(
size = 18,face = "bold"),legend.key.width = unit(1.0, "cm"),legend.key.height = unit(1.0, "cm"),
plot.title = element_text(size = 20,face = "bold",hjust = 0.5))
p2

# combining both plots
library(patchwork)
library(cowplot)
library(grid)
legend <- get_legend(p1)

p1_noleg <- p1 +theme(legend.position = "none")

p2_noleg <- p2 +theme(legend.position = "none")

plots_row <- plot_grid(p1_noleg,p2_noleg,ncol = 2,align = "hv")
combined_pcoa <- plot_grid(plots_row,legend,ncol = 1,rel_heights = c(1, 0.14))
combined_pcoa


ggsave( filename = "results/Combined_PCoA_chemohet.tiff",plot = combined_pcoa,width = 14,height = 8,units = "in",dpi = 600,compression = "lzw",bg = "white")



##stats -----
library(readr)
#### bray ------

mpse_chemo_filt_bray %<>% mp_adonis(.abundance = hellinger , distmethod = "bray",.formula = ~ Columns, permutation = 9999, action = "add") 
adonis <- mpse_chemo_filt_bray %>% mp_extract_internal_attr(name="adonis") %>% mp_fortify() #change mpse as per requirement
adonis
write_tsv(adonis, "results/Adonis_BRAY_Columns_Chemohet.tsv")

#### WUNIFRAC ----
mpse_chemo_filt_wunifrac %<>% mp_adonis(.abundance = total , distmethod = "wunifrac",.formula = ~ Columns, permutation = 9999, action = "add") 
adonis <- mpse_chemo_filt_wunifrac %>% mp_extract_internal_attr(name="adonis") %>% mp_fortify() #change mpse as per requirement
adonis
write_tsv(adonis, "results/Adonis_Columns_Chemohet_WUNIFRAC.tsv")






