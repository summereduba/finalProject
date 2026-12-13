# finalProject | BIOL 589
## Do reef-associated fishes have different morphology and evolutionary optima than non-reef-associated fishes?
### Summer Duba


### Purpose:
This code uses phylogenetic comparative methods to test whether reef-associated fishes have different morphologies (using pgls to test relationships between traits across species, accounting for shared evolutionary history) and evolutionary optima (using OUwie, which jointly models the evolution of discrete and continuous traits) than non-reef-associated fishes. It combines a morphological dataset (Price et al., 2022), ecological data (Froese & Pauly, 2026), and a time-calibrated phylogeny (Rabosky et al., 2018)

### Setup: 
A. (If running for the first time) Install and load packages (lines 9-29 of R Script, see also **Usage** for code).
  * If running on HPC: OUwie and rfishbase are already installed in the conda environment conda-env/ouwie.r45
  * If not running on HPC: OUwie may need a remote to install (see line 11)
  * The rfishbase package scrapes the FishBase online database, so wherever you are running the code will need internet access

B. Open the SLURM job in the terminal and run it (see Usage section). 
        *sbatch finalProject.slurm*

- User settings/configurations in .R script: lines 32-39, can specify output folder, whether or not to run hOUwie (since it takes forever), the number of simulations, alpha, transition model, and whether to re-scale data after pruning to the tree.
- You can change the plot colors in lines 57-66 if you'd like!

### Input: 
The user must have the FishShapesv1 dataset downloaded from the Price et al., 2022 Dryad repository (https://doi.org/10.5061/dryad.vt4b8gtvf). In my code, I have named this file "FishShapesv1.csv", but you can specify the file name in line 33 of the code. Make sure the data file is located in your working directory.

### Usage: 
First-time users should install the following packages prior to running (also commented out in the script):
  ```
install.packages(c("fishtree", "dplyr", "tidyr", "caper", "phytools", "geiger", "ape", "ggplot2", "remotes", "phylolm"))

#If not using conda environment
remotes::install_github("thej022214/OUwie")
install.packages("rfishbase")
```

This script is intended to run top to bottom as a standalone script in R, using the FishShapesv1 file as its only input file.
If you'd like to just run the pgls, only run lines 1-210 or set RUN_HOUWIE = FALSE in line 35.

*Use SLURM script to submit to HPC, make sure Jupyter notebook is set to account = corn, partition = cas*

*The SLURM job will load in the conda environment with the required packages and dependencies for the code to run (module load conda-env/ouwie.r45)* 

*#USAGE: sbatch finalProject.slurm*

### Output: 
Outputs will all be saved to a new folder titled "Output". *Italic represents results outputs*
* reefMorphologyMatched.csv -> dataset with standardized data (species means of log-shape ratios, centered and scaled) pruned to fish with habitat classifications from FishBase and listed on the Fish Tree of Life.
* reefPrunedTree.tre -> tree file from the Fish Tree of Life pruned to matched data set.
* reefTreePlot.pdf -> fan tree of pruned species, with colored dots at tips indicating whether the species is reef-associated or not.
* *pglsResults.csv* -> pgls results for each trait run (including estimate and significance) to evaluate whether reef-associated and non-reef associated fishes significantly differ in anatomical traits.
* pglsEffects.pdf -> plot of trait pgls estimates with CIs and colored by significance.
* houwieFits.rds -> saves finished hOUwie fits after each trait.
* *houwieModelTable.csv* -> model comparison of AICc and BIC weights for OU1 (single-optima) and OUM (multi-optima) models for each trait to evaluate whether reef-associated and non-reef associated fishes have different evolutionary optima across anatomical traits.
* *houwieHypothesisTests.csv* -> summary table comparing OU1 (single-optimum) and OUM (multi-optima) for each trait, listing which model is favored given the delta AICc and delta BIC weights.
* houwieWeights.pdf -> plot of hOUwie model weights per trait.
* houwieOptima.pdf -> estimated optima (theta) from the OUM fits for each trait.

### Figures:
<img width="225" height="225" alt="reefTreePlot" src="https://github.com/user-attachments/assets/1b715480-bea7-4750-a1f8-f6f4e81d6fa6" />

<img width="175" height="125" alt="pglsEffects" src="https://github.com/user-attachments/assets/f76a23cd-9b1b-4543-bf3e-c5c7010b13f5" />

<img width="200" height="250" alt="houwieWeights" src="https://github.com/user-attachments/assets/56627002-3f45-4aa1-a8cc-20ce9d595387" />

