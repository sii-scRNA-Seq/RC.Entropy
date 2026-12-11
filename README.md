# RC.entropy

**Regional Co-occurrence Entropy (RCE) in R**

RC.entropy tests whether pairs of object types (cell types, species, building types…) occur close together more often in some regions than in others. It combines two classical ideas from spatial entropy: partitions of space (Batty) and distance-based co-occurrences (Leibovici).

> 📄 **Paper:** Nemri A, Radulescu O, Claessens A, Otto TD. *A partition-based spatial entropy for co-occurrence analysis with broad application.* bioRxiv (2025). https://doi.org/10.64898/2026.02.23.707425
> 
## What question does the RCE answer?

Existing measures answer one part of the question each:

| Measure | Asks | Uses partitions | Uses co-occurrences |
|---|---|:---:|:---:|
| Batty's entropy | Is type A over-represented in region g? | ✅ | ❌ |
| Leibovici's entropy | Do A and B occur close together? | ❌ | ✅ |
| **RCE** | **Do A and B occur close together more often in region g?** | ✅ | ✅ |

<p align="center">
  <img src="man/figures/fig_S1.png" width="700" alt="Theoretical example: three cinema rooms with the same audience mix but different seating behaviour">
</p>

*Three cinema rooms (partitions g1, g2, g3) with the same number of men (yellow) and women (pink). In g1 people sit alone, in g2 in same-sex groups, and in g3 in couples. Batty's entropy (same mix in every room) and Leibovici's entropy (similar numbers of each pair type overall) see no signal; the RCE detects that the type of co-occurrence depends on the room.*

The RCE can be split into one term per pair type (the **decomposed RCE**), which shows *which* pairs drive the signal and in *which* region. Significance is assessed by permuting the category labels while keeping point locations fixed.

---

## Installation

```r
# install.packages("remotes")
remotes::install_github("sii-scRNA-Seq/RC.Entropy", build_vignettes = TRUE)
library(RC.entropy)
```

## Input

1. **A spatial point pattern** in which each point (cell, building, bird…) carries a category label.
2. **A partition map** dividing the observation area into regions (e.g. tissue regions, districts, habitat types).

## Parameters

| Parameter | Meaning |
|---|---|
| `partition_sel` | Partitions to include in the analysis |
| `d` | Maximum distance between two points for them to count as co-occurring. Use `d = 0` when counts are recorded per site (all individuals at the same site co-occur) |
| `min_coocs` | Minimum number of co-occurrences for a pair type to be included |

## Output

* The overall RCE, absolute and relative (0 to 1). **Lower values mean more signal**: some pairs are concentrated in particular regions.
* The decomposed RCE per pair type, with its counts per partition.
* The same values for the label permutations, to compare the real data against.

---

## Worked examples (vignettes)

| Vignette | Data | Question |
|---|---|---|
| `alzheimer_example.Rmd` | Xenium spatial transcriptomics, Alzheimer's disease mouse brain (10x Genomics) | Which astrocyte and microglia subtypes co-occur around amyloid plaques? |
| `village_example.Rmd` | Drone imagery of Dennery Village, St Lucia (OpenAerialMap) | Does social mixing of neighbours (intact vs damaged roofs) differ between districts? |
| `birds_example.Rmd` | Bird survey, Disney Wilderness Preserve, Florida (spAbundance) | Does vegetation cover shape which bird species occur together? |

```r
browseVignettes("RC.entropy")
```

Processed data for the Alzheimer example are on Zenodo: https://doi.org/10.5281/zenodo.15966249

### Packages needed for the vignettes

`dplyr`, `tidyr`, `ggplot2`, `patchwork`, `scatterpie`, `ggforce`, `RColorBrewer`, `scales`, `sf`, `spatstat`, `SpatEntropy`, `spAbundance`, `Seurat`, `clustree`

---

## Limitations

* The current implementation handles up to 46,340 points, because it stores n × n distance matrices.
* Pairs with very few co-occurrences give unstable entropy values; set `min_coocs` accordingly.
* Results depend on the choice of partition and of `d`, which should be guided by prior knowledge of the system.

---

## Citation

If you use RC.entropy, please cite:

> Nemri A, Radulescu O, Claessens A, Otto TD. A partition-based spatial entropy for co-occurrence analysis with broad application. *bioRxiv* (2025). https://doi.org/10.1101/XXXX.XX.XX.XXXXXX

## Authors

Adnane Nemri<sup>1,2,3</sup>, Ovidiu Radulescu<sup>1</sup>, Antoine Claessens<sup>1</sup>, Thomas D. Otto<sup>1,2,3,4</sup>

1. LPHI, University of Montpellier, CNRS, INSERM, Montpellier, France
2. School of Infection & Immunity, University of Glasgow, United Kingdom
3. Bernhard Nocht Institute for Tropical Medicine, Hamburg, Germany
4. University of Hamburg, Germany

Contact: thomas.otto@bnitm.de · Issues: https://github.com/sii-scRNA-Seq/RC.Entropy/issues

## License

MIT



old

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






