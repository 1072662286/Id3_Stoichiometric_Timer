# Id3_Stoichiometric_Timer
Id3_Stoichiometric_Timer
# Id3_Stoichiometric_Timer

This repository contains the R scripts used for the data analysis and figure generation in the manuscript: 
**"A quantitative stoichiometric timer model reveals Id3 as a non-redundant gatekeeper of neural commitment downstream of BMP-SMAD1/5 signaling"**

Overview
This repository provides the custom R scripts to reproduce the single-cell RNA sequencing (scRNA-seq) analysis, genomic distribution analysis, and statistical tests presented in the paper. The scripts cover the stoichiometric dynamics of Id1/Id2/Id3, SMAD15 binding motif enrichment, and related downstream analyses.

Repository Structure
Below is an overview of the scripts and their corresponding analyses in the manuscript:

*   **Data Preprocessing & Extraction**
    *   `Candidate_Gene_Extraction.R`: Extracts candidate genes from the dataset. 
*   **Single-cell RNA-seq Analysis (scRNA)**
    *   `Figure_scRNA_Quadrant.R`: Generates quadrant plots for scRNA-seq data.
    *   `Figure_scRNA_SmoothCurves.R`: Generates smooth curves for gene expression dynamics.
    *   `Id1_Id2_Id3_dynamics_during_mESC_NP_differentiation.R`: Analyzes the expression dynamics of Id1, Id2, and Id3.
    *   `Id3_expression_dynamics_8batches.R`: Analyzes Id3 expression across 8 different batches.
    *   `up_60h_expression_levels.R`: Calculates expression levels at the 60h time point.
*   **Genomic & Motif Analysis**
    *   `Conserved_SMAD15_binding_Id3.R`: Analyzes conserved SMAD15 binding sites on the Id3 gene.
    *   `Genomic_Distribution_SMAD15_Peaks.R`: Plots the genomic distribution of SMAD15 peaks.
    *   `SBE_Motif_Enrichment_Id3_SMAD15_Peaks.R`: Performs SBE motif enrichment analysis.
*   **Statistical & Enrichment Analysis**
    *   `GO_Enrichment_1133_Genes.R`: Performs Gene Ontology (GO) enrichment analysis for the 1133 target genes.
    *   `Permutation_Test.R`: Runs permutation tests for statistical significance.
    *   `Tans_Dynamics_Id3_Tcf3_Ratio.R`: Calculates the dynamics of the Id3/Tcf3 ratio.

System Requirements
*   **Operating System**: Tested on Windows 10.
*   **Software**: R (version 4.6.2). We highly recommend using **RStudio**.

### Dependencies
The scripts rely on standard R packages for scRNA-seq and genomic analysis. Before running the scripts, please install the required packages. Since some packages (e.g., Seurat, clusterProfiler) are hosted on Bioconductor, please use the following code to install them:

```R
# Install BiocManager first if you haven't
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install CRAN packages (for plotting and data manipulation)
install.packages(c("ggplot2", "dplyr", "tidyr"))

# Install Bioconductor packages (for single-cell and enrichment analysis)
BiocManager::install(c("Seurat", "clusterProfiler", "org.Mm.eg.db"))
# Note: Replace the package names above with the actual packages used in your scripts.

Usage and Reproduction
Because the raw sequencing data (e.g., large FASTQ or BAM files) exceed the size limits of GitHub, we have provided instructions below for full reproduction.
The raw data generated and/or analyzed during the current study are available in the NCBI Gene Expression Omnibus (GEO) repository under accession numbers GSE85234, GSE1810980, and GSE85797.
1.	Open RStudio and set the working directory to this repository folder.
2.	Ensure all dependencies are installed.
3.	Run the scripts sequentially. For example, to reproduce the GO enrichment analysis:
source("GO_Enrichment_1133_Genes.R")
4.	Each script will output the respective figures (e.g., Figure 1, Figure 2) and intermediate data tables.

License
This project is licensed under the MIT License. See the LICENSE file for details.

Citation
If you use these scripts in your research, please cite our paper:
Lina Liu. A quantitative stoichiometric timer model reveals Id3 as a non-redundant gatekeeper of neural commitment downstream of BMP-SMAD1/5 signaling. BMC Bioinformatics , Year.
https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg
Contact
For any questions or bug reports, please contact:
•	Lina Liu
•	Email: 1072662286@qq.com
•	Affiliation: The Second Affiliated Hospital of University of South China, University of South China, Hengyang, Hunan, 421001, China


