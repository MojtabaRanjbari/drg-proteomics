# DRG proteomics: assembled vs monolayer

This is the R code I wrote for the differential protein abundance part of my MSc thesis, *Proteomic studies performed on bovine dorsal root ganglions (DRG) cultured in the presence and absence of sound patterning* (MSc in Medical Biotechnologies, University of Eastern Piedmont, 2025/2026).

The comparison is between bovine DRG cells grown as sound-patterned multicellular constructs ("assembled", `B2M` in the data) and cells grown as a normal monolayer ("monolayer", `Random` in the data). The script makes the volcano plot and the heatmap that appear as Figures 2 and 3 in the thesis. Figures 4 and 5 (pathways and networks) were made by the lab in IPA, so they aren't in here.

## What's in the repo

```
drg-proteomics/
├── scripts/
│   └── DRG_Proteomics.R    the analysis
├── data/                   put the input file here (not included)
├── results/                written by the script (not tracked)
├── sessionInfo.txt         R and package versions I used
└── .gitignore
```

## Input data

The data file isn't shared here. If you have it, save it as `data/normalized_data.xlsx`. The script only reads the first sheet, which looks like this:

- rows 1 and 2 are headers (sample names, then group names), and every row after that is one protein
- column A is the protein label, written as `UniProtID|ENTRY_BOVIN|protein name`
- columns B-D are the three assembled samples (D3, D2, D1)
- columns E-G are the three monolayer samples (D3, D2, D1)
- column H is empty
- columns I-L hold the assembled mean, the monolayer mean, the fold change (assembled / monolayer) and the p-value from Excel's `TTEST` (two-tailed, two-sample, equal variance)

The values in this table were already normalized when I got it, so the script uses them as they are.

## How the table was made

I didn't start from the raw mass spec data. Everything up to the table above was done by the host lab:

1. The six samples were run on LC-MS/MS in DIA mode (Orbitrap Exploris 480 with FAIMS). The raw files for this experiment are on PRIDE, dataset PXD063249.
2. Proteins were identified and quantified in DIA-NN 1.8.1 (library-free, UniProt *Bos taurus* reviewed, 1% FDR).
3. The protein table was then filtered and normalized by sum, so each sample adds up to 1000. Nothing was log-transformed. I don't know the exact filtering rule or how missing values were handled.
4. The means, fold changes and p-values were added in Excel. The p-values are not corrected for multiple testing.

## What the script does

It reads the table and checks for missing values, then recalculates the group means and fold changes in R and compares them with the Excel numbers (they match to rounding error). The p-values are taken straight from the Excel file.

A protein counts as changed when p < 0.05 and the fold change is at least 1.5 or at most 1/1.5. On the volcano plot (log2 fold change vs -log10 p) I labelled every protein that went up in the assembled cultures, plus the 10 down-regulated ones with the lowest p-values. ggrepel places the labels randomly, so I fixed the seed to get the same figure on every run.

The heatmap shows the significant proteins, scaled per protein (z-scores) and clustered with Euclidean distance and complete linkage.

## Output

Everything goes into `results/`:

| File | What it is |
|---|---|
| `volcano_assembled_vs_monolayer.png` / `.pdf` | volcano plot |
| `heatmap_assembled_vs_monolayer.png` / `.pdf` | heatmap |
| `all_proteins_with_R_reanalysis.csv` | every protein with the recalculated values and its category |
| `significant_proteins_76down_4up.csv` | only the significant proteins |
| `labeled_proteins_on_volcano.csv` | the proteins labelled on the volcano plot |

## Requirements

I ran it with R 4.5.1 on Windows 11, using readxl 1.4.5, dplyr 1.2.1, stringr 1.6.0, ggplot2 4.0.3, ggrepel 0.9.8 and pheatmap 1.0.13. The full session details are in `sessionInfo.txt`. To install the packages:

```r
install.packages(c("readxl", "dplyr", "stringr", "ggplot2", "ggrepel", "pheatmap"))
```

## Author

Mojtaba Ranjbari Kojabad
