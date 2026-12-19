# TFBSpedia_figures

Code that draws the main and supplementary figures of the TFBSpedia paper.

Each script builds every panel of one figure, saves the panels and the combined figure as PDF and PNG, and writes the values plotted in each panel to a tab-separated table.

## Scripts

| Script | Figure | Panels |
| --- | --- | --- |
| `Figure1_data.R` | Figure 1 | Computes the region overlap between databases (hg38 and mm10) plotted in panels B and C |
| `Figure1.R` | Figure 1 | A: UM workflow. B, C: region overlap between databases in hg38 and mm10 |
| `Figure2.R` | Figure 2 | A: Union and Intersection TFBS sets. B: annotations used for the evaluation. C: regulatory elements. D: histone modifications. E: TE, variable CpGs, GWAS and cCREs. F: Codebook. G: eQTLs across GTEx tissues. H: ENCODE blacklist. I: biological coverage and odds ratio |
| `Figure3.R` | Figure 3 | A–D: radar, scaled radar and rank sum of the Dice coefficient, biological coverage, functional recall and odds ratio |
| `Figure4.R` | Figure 4 | A, B: importance score by confidence score and by number of cells or tissues. C: query of TFBSpedia. D: data integrated in TFBSpedia. E: TF sites around rs339331. F: TFBSpedia region on rs72725854. G: scores of ClinVar non-coding pathogenic and benign variants |
| `FigureS1.R` | Supplementary Figure S1 | A: UM filtering steps. B, C: number of TFBSs per TF-cell line pair, FIMO vs Homer2 and FIMO vs TOBIAS. D: coverage similarity of TF-cell line pairs. E–G: UM sites and the DHS Index |
| `FigureS2.R` | Supplementary Figure S2 | A–C: hg38 evaluation region coverage, TFBS database coverage and region length. D–F: the same for mm10. G–I: Union TFBSpedia length and enrichment of the longest 25% and shortest 75% of regions in SEdb super-enhancers |
| `FigureS3.R` | Supplementary Figure S3 | A–E: mm10 regulatory elements, histone modifications, TE, cCREs and ENCODE blacklist |
| `FigureS4.R` | Supplementary Figure S4 | A, B: distribution of the confidence score and the importance score with the suggested thresholds. C: overlap of the regions passing the two thresholds |
| `FigureS5.R` | Supplementary Figure S5 | A–D: TFBSpedia regions supported by a single assay or shared between assays |
| `All_figures_summary.py` | All | Collects the final figures and builds one summary PDF with one figure per page, plus two manuscript PDFs with the same pages (main figures only, supplementary figures only) |

## Requirements

- R 4.1.1
- CRAN: `data.table`, `ggplot2`, `patchwork`, `ggrepel`, `ggseqlogo`, `ggtext`, `RColorBrewer`, `scales`, `systemfonts`
- Bioconductor: `GenomicRanges`, `chipenrich.data`
- GitHub: `ggradar` (`ricardo-bion/ggradar`)
- Python 3 and Ghostscript, only for `All_figures_summary.py`

## Running

The input and output folders are set as variables at the top of each script. They point to the folders used for the paper, so change them before running:

- `DATA`: folder that receives the table of plotted values of each panel, one sub-folder per panel (`Figure1A/`, `Figure1B/`, ...)
- `FIG`: folder that receives the figures
- the other variables (`TAB`, `ENR`, `SQL`, `REV`, ...): result tables of the TFBSpedia analysis that the script reads

```bash
Rscript Figure1_data.R   # before Figure1.R
Rscript Figure1.R
Rscript Figure2.R
Rscript Figure3.R
Rscript Figure4.R
Rscript FigureS1.R
Rscript FigureS2.R
Rscript FigureS3.R
Rscript FigureS4.R
Rscript FigureS5.R
python3 All_figures_summary.py   # after all figures exist
```

The result tables that the scripts read are produced by the TFBSpedia analysis and are not part of this repository. The lines starting with `####` followed by a path above a panel name the analysis scripts that produced the inputs of that panel.
