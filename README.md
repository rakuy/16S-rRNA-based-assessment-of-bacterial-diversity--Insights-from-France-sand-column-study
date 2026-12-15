# 16S rRNA-based bacterial diversity analysis-Insights from France sand column study
Codes were used for bacterial community analysis and figure generation. MinION-based full-length 16S rRNA sequencing was performed for sand samples from 5 experimental sand columns mimicking MAR systems. 

# Raw sequence data availability 
Raw sequencing data are available in the NCBI SRA under BioProject accession: PRJNA1576614 with release data of 2027-01-31

# R codes used for data analysis 
1. 01_alpha_diversity.R: The code was used to calculate alpha diversity measures from phyloseq object (converted to mpse table with MicrobiotaProcess R package). The alpha diverity measures included Faith's PD, Shannon diversity, and observed richness.
2. 02_beta_diversity.R: Beta diversity analysis using Bray-Curtis and weighted UniFrac and visualization using PCoA and PERMANOVA
3. 03_dbRDA.R: The code was used to perform distance-based redundancy analysis of bacterial communities with DOC, SUV-A, and DO as environmental varaiables
4. 04_Chemoheterotrophy_analysis.R: The code was used to infer the diversity of putative chemoheterotrophs and their association with environmental variables. FAPROTAX-based functional annotation results were used to understand the chemoheterotrophic taxa in the entire community data.
