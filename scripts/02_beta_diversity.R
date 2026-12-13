# beta diversity analysis
##https://bioconductor.posit.co/packages/3.24/bioc/vignettes/MicrobiotaProcess/inst/doc/MicrobiotaProcess.html

# loading library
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
library(patchwork)
library(cowplot)
library(grid)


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


# file conversions for further processing -----


# mpse -----
mpseAll<- as.MPSE(ps2)
mpseAll

# 10 % prevalence filtering -----
mpseAll_fil <- mpseAll %>% mp_filter_taxa(.abundance = Abundance, min.prop = 0.1) 
mpseAll_fil


# distance calculation for beta diversity -----
## using Bray-Curtis -----
mpse_col_bd_bray <- mpseAll_fil
mpse_col_bd_bray  %<>% mp_decostand(.abundance = Abundance, method = "hellinger")
mpse_col_bd_bray %<>%mp_cal_dist(.abundance = hellinger, distmethod = "bray")
mpse_col_bd_bray  %<>%mp_cal_pcoa(.abundance = hellinger, distmethod = "bray")

## using wunifrac --------
mpse_col_bd_wunifrac <- mpseAll_fil
mpse_col_bd_wunifrac  %<>% mp_decostand(.abundance = Abundance, method = "total")
mpse_col_bd_wunifrac %<>%mp_cal_dist(.abundance = total, distmethod = "wunifrac")
mpse_col_bd_wunifrac  %<>%mp_cal_pcoa(.abundance = total, distmethod = "wunifrac")


### arranging groups for plotting
mpse_col_bd_bray$Columns <- factor(mpse_col_bd_bray$Columns,
levels = c("TWW-C", "CFMF-C", "O3-C", "MFO3-C", "NF-C"))

mpse_col_bd_wunifrac$Columns <- factor(mpse_col_bd_wunifrac$Columns,
levels = c("TWW-C", "CFMF-C", "O3-C", "MFO3-C", "NF-C"))

mpse_col_bd_bray$Collection_month <- factor(mpse_col_bd_bray$Collection_month,
levels = c("July_2024", "Nov_2024",  "April_2025",  "July_2025"))

mpse_col_bd_wunifrac$Collection_month <- factor(mpse_col_bd_wunifrac$Collection_month,
levels = c("July_2024", "Nov_2024",  "April_2025",  "July_2025"))

labels_group <- group_labels <- c("TWW-C" = "TWW-C", "CFMF-C"= "CF+MF-C",
"MFO3-C"= "MF+O3-C", "O3-C" = "O3-C", "NF-C"  = "NF-C")

### plotting Bray-Curtis -------

p1 <- mpse_col_bd_bray %>%mp_plot_ord(.ord = pcoa,.group = Columns,.starshape = Collection_month,
.color = Columns,ellipse = TRUE,show.side = FALSE,show.adonis = FALSE,show.legend = TRUE) +
  scale_starshape_manual(values = c("July_2024"  = 13,"Nov_2024"   = 15,"April_2025" = 11,"July_2025"  = 12)) +
scale_color_manual(values = pretreat_colors_aLL ,labels = labels_group) +
scale_fill_manual(values = pretreat_colors_aLL,labels = labels_group) +
scale_size_continuous(range = c(1, 3),guide = guide_legend(override.aes = list(starshape = 10))) +
geom_text(aes(label = Sample),size = 2.5,vjust = -0.3,fontface = "bold",check_overlap = TRUE) +
ggtitle("Bray-Curtis Distance") +
guides(fill = "none", color = guide_legend(title = "Columns",
order = 1,nrow = 1,byrow = TRUE),starshape = guide_legend(title = "Collection months",
order = 2,nrow = 1,byrow = TRUE)) +
theme(axis.title.x = element_text(size = 18, face = "bold"),
axis.title.y = element_text(size = 18, face = "bold"),
axis.text.x = element_text(size = 16, face = "bold"),
axis.text.y = element_text(size = 16, face = "bold"),
legend.position = "bottom",legend.box = "vertical",
legend.text = element_text(size = 18,face = "bold"),
legend.title = element_text(
size = 18,face = "bold"),legend.key.width = unit(1.0, "cm"),
legend.key.height = unit(1.0, "cm"),plot.title = element_text(
size = 20, face = "bold",hjust = 0.5))

p1

### plotting weighted unifac ------
p2 <- mpse_col_bd_wunifrac %>% mp_plot_ord(.ord = pcoa,.group = Columns,
.starshape = Collection_month,.color = Columns,ellipse = FALSE,
show.side = FALSE,show.adonis = FALSE,show.legend = TRUE
) +scale_color_manual(values = pretreat_colors_aLL) +
scale_fill_manual(values = pretreat_colors_aLL) +scale_size_continuous(
range = c(1, 3),guide = guide_legend(override.aes = list(starshape = 10))) +
geom_text(aes(label = Sample),size = 2.5,vjust = -0.3,fontface = "bold",check_overlap = TRUE) +
ggtitle("Weighted UniFrac Distance") +theme(
axis.title.x = element_text(size = 18, face = "bold"),
axis.title.y = element_text(size = 18, face = "bold"),
axis.text.x = element_text(size = 16, face = "bold"),
axis.text.y = element_text(size = 16, face = "bold"),
plot.title = element_text(
size = 20,face = "bold",hjust = 0.5), legend.position = "bottom")

p2

### for combining both plots in one figure

# legend from p1
legend <- get_legend(p1)

# removinf legends
p1_noleg <- p1 +theme(legend.position = "none")
p2_noleg <- p2 +theme(legend.position = "none")

# combining images
plots_row <- plot_grid(p1_noleg,p2_noleg, ncol = 2,align = "hv")

# adding legends at bottom
combined_pcoa <- plot_grid(plots_row,legend,ncol = 1,rel_heights = c(1, 0.14))
combined_pcoa

ggsave(filename = "results/Combined_PCoA.pdf",
  plot = combined_pcoa,width = 14,height = 8,units = "in",
  device = cairo_pdf,bg = "white")

ggsave(filename = "results/Combined_PCoA.tiff",
  plot = combined_pcoa,width = 14,height = 8,units = "in",dpi = 600,
  compression = "lzw",bg = "white")

## beta diversity stats (PERMANOVA:Adonis) -----

library(readr)

#### for Bray-Curtis ------

mpse_col_bd_bray %<>% mp_adonis(.abundance = hellinger , distmethod = "bray",
.formula = ~ Columns, permutation = 9999, action = "add") 
adonis <- mpse_col_bd_bray %>% mp_extract_internal_attr(name="adonis") %>% mp_fortify() 
adonis
write_tsv(adonis, "results/Adonis_Bray_curtis.tsv")

#### for weighted UniFrac ----

mpse_col_bd_wunifrac %<>% mp_adonis(.abundance = total , distmethod = "wunifrac",
.formula = ~ Columns, permutation = 9999, action = "add") 
adonis <- mpse_col_bd_wunifrac %>% mp_extract_internal_attr(name="adonis") %>% mp_fortify() 
adonis
write_tsv(adonis, "results/Adonis_wunifrac.tsv")

