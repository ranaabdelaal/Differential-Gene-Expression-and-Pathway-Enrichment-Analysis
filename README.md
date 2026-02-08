* Differential Gene Expression and Pathway Enrichment Analysis

This project implements a complete RNA-seq differential gene expression (DEG) analysis pipeline in Python, followed by GO and KEGG pathway enrichment analysis and visualization. The workflow processes gene expression data, compares tumor vs control samples, identifies significant DEGs, and performs functional interpretation using enrichment analysis.

* Features

Data import and cleaning, CPM normalization, and log2 transformation. Sample grouping (Tumor vs Control) using metadata. Normality testing (Shapiro–Wilk)

*Statistical testing:

Mann–Whitney U test or t-test
Benjamini–Hochberg FDR correction
Fold change and log2FC calculation
DEG classification (up / down / equal)

*Visualization:

Boxplots
PCA plots
QQ plots
Volcano plot
Heatmap of top DEGs

*Pathway enrichment:

GO Biological Process
KEGG pathways (via Enrichr / gseapy)

* How to Run

Open the notebook in VS Code or Jupyter
Update file paths for: expression data and metadata file
Run cells in order
Results and plots will be generated automatically

* Outputs

DEG results table with FDR and fold change
Volcano and heatmap visualizations
GO and KEGG enrichment tables and plots
Pathway gene lists for selected terms

For research use in transcriptomics and cancer gene expression analysis.
