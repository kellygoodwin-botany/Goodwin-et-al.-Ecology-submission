# Facilitation collapse following foundational species loss varies along a stress gradient

This R project investigates how understory plant communities reassemble following whitebark pine 
mortality in Grand Teton National Park. Trees were assigned to live, dying, or dead status categories 
in deeper soils or rocky slope habitat types (ground substrate). We looked at changes in species richness, 
percent cover, and composition in 3 quadrats placed at the base of each sampled tree.
Comparisons were made between status-habitat combinations to parse environmental filtering and 
facilitation effects.

## Requirements
- R (version 4.5.2 or later)
- Packages: 'csv', 'tidyverse', 'dplyr', 'tidyr', 'vegan', 'betareg', 'pairwiseAdonis',
            'ggplot2', 'ggordiplots', 'ggrepel', 'patchwork',
            'httr2', 'sf', 'png', 'terra', 'remotes'

Install required packages:
pairwiseAdonis should be installed from GitHub
```install.packages("remotes")
remotes::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
```

## How to Run
1. Open the project in RStudio.
2. Set your working directory.
3. Inputs: "t_data" is the understory species data in long format where 'id' is the sampled tree,
           "stem_data_total" is the data for each sampled tree, including DBH (diameter at breast height) and coordinates,
           "square" is the plot grid coordinates
4. Outputs: 2 satellite images,
            Figure 2 (stem map of sampled trees with satellite imagery as background),
            Figure 3 (bar chart of functional type proportion for species richness and cover),
            Figure 4 (non-metric multidimensional scaling [NMDS] of understory composition),
            Table 1 (species inventory of the plot with average percent cover by species),
            3 supplemental tables (cumulative cover change, basic inventory, centroids for NMDS)

## Files
- Goodwin_Ecology_20261208.R 
