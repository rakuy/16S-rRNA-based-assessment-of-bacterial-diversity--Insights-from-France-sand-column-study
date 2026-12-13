# Alpha diversity
##https://bioconductor.posit.co/packages/3.24/bioc/vignettes/MicrobiotaProcess/inst/doc/MicrobiotaProcess.html
##https://chiliubio.github.io/microeco_tutorial/

# loading the library ----------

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


set.seed(123456789)

# read phyloseq object ps2 -----
ps2 <- readRDS("data/phyloseq_objects/ps2.rds")

# conversion of ps2 to mpse (for analysis) and microeco table format (for checking tree)
mpseAll<- as.MPSE(ps2) # was used for alpha div analysis below

mtpsAll <- phyloseq2meco(ps2) # was used only for checking tree consistency
mtpsAll
setdiff(rownames(mtpsAll$otu_table), mtpsAll$phylo_tree$tip.label)


# alpha diversity calculation  ----------

mpseAll <- mpseAll %<>% mp_rrarefy(.abundance=Abundance)
mpseAll

## calculating Faith's PD -------

mpseAll %<>% mp_cal_pd_metric(.abundance = RareAbundance, metric = c("PD"),
 abundance.weighted =FALSE, seed=123456789)

## calculating non-phylogenetic diversity  --------

mpseAll %<>% mp_cal_alpha(.abundance = RareAbundance, metric = c("Shannon", 
"Observe"), abundance.weighted =FALSE, seed=123456789)

### writing alpha div table ------

alpha_table <- mpseAll %>%
  dplyr::select(Sample, Columns, Duration_Days, PD, Observe, Shannon) %>%
  distinct()
alpha_table

write.csv(alpha_table, "alpha_div.csv", row.names = FALSE)


## summarizing median and IQR values ---
### grouped by columns pooled across all timepoints

alpha_med <- mpseAll %>%group_by(Columns) %>%summarise(n = n_distinct(Sample),
PD_median = median(PD, na.rm = TRUE),
PD_Q1 = quantile(PD, 0.25, na.rm = TRUE),
PD_Q3 = quantile(PD, 0.75, na.rm = TRUE),
PD_IQR = IQR(PD, na.rm = TRUE),Shannon_median = median(Shannon, na.rm = TRUE),
Shannon_Q1 = quantile(Shannon, 0.25, na.rm = TRUE),
Shannon_Q3 = quantile(Shannon, 0.75, na.rm = TRUE),
Shannon_IQR = IQR(Shannon, na.rm = TRUE),Observe_median = median(Observe, na.rm = TRUE),
Observe_Q1 = quantile(Observe, 0.25, na.rm = TRUE),
Observe_Q3 = quantile(Observe, 0.75, na.rm = TRUE),
Observe_IQR = IQR(Observe, na.rm = TRUE),.groups = "drop")

write.csv(alpha_med,"Alpha_div_summary.csv",row.names = FALSE)
