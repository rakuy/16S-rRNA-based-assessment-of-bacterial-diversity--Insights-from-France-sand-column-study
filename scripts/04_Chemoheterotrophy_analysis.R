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






