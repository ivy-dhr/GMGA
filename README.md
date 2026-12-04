# GMGA

This repository contains scripts for reconstructing and characterizing metagenome-assembled genomes from 456 sequencing runs across four study-defined black soil regions. The released catalogue contains 3,788 MAGs. The functional analysis covers 2,098 representatives selected by dereplication at 95% ANI.

## Reproduce the functional heatmap

Run the following command from the repository root with R and the `pheatmap` package installed.

```sh
Rscript figures/functional_heatmap/function_analyze.R
```

The plot uses the bundled [heatmap input](workflow/04_functional_annotation/results/function_input_2098.tsv.gz). Each row contains a representative MAG, its phylum, a KO, a KEGG category and subcategory, and a count of distinct proteins assigned to that KO in the MAG. The script sums these counts by phylum and functional subcategory and plots the log10 of each sum plus one. It writes [the PDF](figures/functional_heatmap/function_heatmap.pdf), [the PNG](figures/functional_heatmap/function_heatmap.png), and [the underlying grouped counts](figures/functional_heatmap/function_heatmap_summary.tsv) alongside the plotting script. These counts have a different unit from the presence indicator in Supplementary Table S3.

## Reproduce the metabolic Sankey diagrams

Figure 3b–e links phyla, metabolic functions and gene symbols. The [Sankey directory](figures/sankey/) contains the plotting scripts, their CSV inputs, and the PDF and PNG for each panel.

| Panel | Input table | PDF |
| --- | --- | --- |
| 3b · Carbon | `fb.carbon.csv` | [Carbon diagram](figures/sankey/Sankey_microbeTop15_Carbon%20Metabolism_4x3rev.pdf) |
| 3c · Nitrogen | `fb.nitro.csv` | [Nitrogen diagram](figures/sankey/Sankey_microbeTop15_Nitrogen%20Metabolism_4x3rev.pdf) |
| 3d · Sulfur | `fb.sulfur.csv` | [Sulfur diagram](figures/sankey/Sankey_microbeTop15_Sulfur%20Metabolism_4x3rev.pdf) |
| 3e · Phosphorus | `P_metabolism_phylum_gene_2098.csv` | [Corrected phosphorus diagram](figures/sankey/Sankey_microbeTop15_Phosphorus%20Metabolism_4x3rev_corrected.pdf) |

The carbon, nitrogen and sulfur scripts count rows in the original panel input tables and use the shared `fun_key_genedataS7_cleaned.csv` to order the genes. The archived carbon and nitrogen plots both display “Sulfur Metabolism” in the title. The filenames and input tables identify the corresponding panels.

The corrected phosphorus panel uses only `P_metabolism_phylum_gene_2098.csv` and `桑基图磷代谢-corrected.R`. Its link widths use `n_MAGs`, the number of representative MAGs in each phylum carrying the indicated marker (`phoD`, `phoA` or `pstB`). Each panel shows the top 15 phyla by its own count and groups the remaining phyla under “Others”.

Run these commands from the repository root with the R packages `ggplot2`, `ggsankeyfier`, `dplyr` and `RColorBrewer` installed. The carbon, nitrogen and sulfur scripts also use `readr`. Each command writes a PNG and a PDF beside the script.

```sh
Rscript "figures/sankey/桑基图交叉最少carbon-review.R"
Rscript "figures/sankey/桑基图交叉最少nitrogen-review.R"
Rscript "figures/sankey/桑基图交叉最少sulfur-review.R"
Rscript "figures/sankey/桑基图磷代谢-corrected.R"
```

## Rebuild the functional tables from eggNOG annotations

The [Python script](workflow/04_functional_annotation/rebuild_functional_annotation_2098.py) uses the standard library. Supply a folder containing the eight study batches named `egg_result_1.emapper.annotations` through `egg_result_8.emapper.annotations`, and the study KO mapping file `ko_20250925(222).txt`. Replace the two input paths in the example with their locations.

```sh
python workflow/04_functional_annotation/rebuild_functional_annotation_2098.py --annotations-dir "/path/to/batches" --ko-map "/path/to/ko_20250925(222).txt"
```

The script reads the [representative taxonomy table](figures/catalogue_quality/2098_Species%20Annotation.tsv) and checks its genome IDs against the representative flag in the [released catalogue](metadata/3788_MAGs.tsv). It writes six tables under `workflow/04_functional_annotation/results/`, including `function_input_2098.tsv`. The plotting command automatically uses this rebuilt TSV when present. Published [coverage and marker summaries](workflow/04_functional_annotation/summary_tables/) provide reference counts for comparison.

For a separate run, pass `--outdir` to Python, then pass the resulting input path and an output directory to R.

```sh
Rscript figures/functional_heatmap/function_analyze.R "other_results/function_input_2098.tsv" "other_figures"
```
