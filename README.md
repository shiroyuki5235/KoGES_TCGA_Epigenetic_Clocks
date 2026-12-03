# KoGES–TCGA Epigenetic Clocks

Analysis code **v1.0.0** for *Directional discordance among DNA methylation clocks in tumor–adjacent normal comparisons across 15 cancer types*.

This workflow uses four DNA methylation clocks to estimate age- and sex-adjusted differences between tumors and adjacent normal tissues across 15 TCGA cancer types. It uses KoGES blood specimens for the reference analysis.

## Inputs and software

- Prepare the 90 files listed in [Input_File_List.csv](Input_File_List.csv) under **Input_20261116** beside the repository. Access to KoGES and TCGA data follows the source conditions. The inventory shows the input layout expected by the scripts.
- Run in Windows R. The final analysis used R 4.6.2 (ucrt). See [Package_Versions.csv](Execution_Records/Package_Versions.csv).
- Set the R working directory to the repository root, or set **KAGE_CODE_DIR** to its absolute path. If the input directory is elsewhere, set **KAGE_BUNDLE** to the parent of **Input_20261116**.

## Run order

Run each R script in a fresh R session.

| Order | R script | Output |
|---|---|---|
| 1 | 00_Preflight.R | Software environment check |
| 2 | 90_Full_Legacy_Analysis_From_Raw.R | Raw analysis baseline and KoGES reference |
| 3 | 02_Corrected_TCGA_From_Raw.R | TCGA clock scores |
| 4 | 03_Analyse_TCGA_Three_Scenarios.R | Main, paired, and sensitivity analyses |
| 5 | 04_Export_Manuscript_Tables.R | Tables 1–2 and S1–S7 |
| 6 | 05_Draw_Figures_1_2_3_S1.R | Figures 1–3 and S1 |
| 7 | 06_Draw_FigureS2_KoGES.R | Figure S2 |
| 8 | 08_Collect_Final_Outputs.R | Submission tables and figure files |

Figure scripts export vector PDF and 1200 dpi TIFF. **Duplicate_Resolution.csv** records the TCGA sample handling rule used in the analysis.

## Citation

The R analysis code for version `v1.0.0` is archived on Zenodo at [10.5281/zenodo.24786407](https://doi.org/10.5281/zenodo.24786407).
