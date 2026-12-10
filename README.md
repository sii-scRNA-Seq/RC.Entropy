# RC_Entropy
Regional Co-occurence Entropy implementation in R (Nemri et al)

Partition-based spatial entropy for co-occurrence analysis with application in spatial multi-omics  
Adnane Nemri(1,2), Ovidiu Radulescu(1), Antoine Claessens(1), Thomas D. Otto(1,2)
1. LPHI, CNRS, University of Montpellier, INSERM, Montpellier, France
2. School of Infection & Immunity, University of Glasgow, United Kingdom


A spatial entropy measure that detects when categorical co-occurrences happen preferentially in specific environments. To run, users provide a spatial point pattern of individuals (cells, buildings…) labelled as categories. They also provide a map indicating the partitions as well as a selection of the partitions of interest (partition_sel ). There are 2 other user-chosen parameters input, which must be adapted to the data at hand. These include d, the maximum distance between two points to consider them co-occurrent; and min_coocs, the minimum count of a specific co-occurence pair to include it in the analysis. It takes as input a spatial point pattern of categorical data and partition information. The algorithm returns tables with decomposed RCE and the overall RCE.

Written in R. Requires the following R libraries to run on the 3 example datasets (see vignettes):  
dplyr  
patchwork  
ggplot2  
scatterpie  
tidyr  
RColorBrewer  
ggforce  
scales  
sf  
SpatEntropy  
spatstat  
spAbundance  
Seurat  
clustree  






