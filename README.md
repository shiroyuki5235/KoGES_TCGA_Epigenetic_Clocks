# KoGES–TCGA Epigenetic Clocks

R code for *Directional discordance among DNA methylation clocks in tumor–adjacent normal comparisons across 15 cancer types*.

## Analysis

The primary TCGA analysis uses 6,188 specimens from 5,517 patients across 15 cancer projects, including 671 matched tumor–adjacent normal pairs. It compares Horvath pan-tissue, Hannum, DNAm PhenoAge and Horvath Skin and Blood on the same complete specimens. The models adjust for age and recorded sex, where applicable, and account for within-patient correlation. A patient-clustered CR2 alternative handles singular or otherwise unsuitable mixed-model fits. The primary FDR family comprises 60 tissue contrasts.

Matched pairs, spline age models, women-only BRCA contrasts and alternative project sets assess sensitivity. The KoGES analysis supplies a blood reference based on 2,371 participants for the supplementary analyses. The main TCGA models use the original clock scores.

Nine projects showed both positive and negative adjusted estimates. In eight, individual contrasts in both directions met FDR < .05. These results describe clock-dependent tissue-score differences; the directions are not a formal interaction test between clocks.

## Data and environment

The repository contains the analysis scripts, the [90-file input inventory](Input_File_List.csv) and the [duplicate-resolution rule](Duplicate_Resolution.csv). Follow the access and source information in [DATA_SOURCES.md](DATA_SOURCES.md) to prepare the authorized inputs. Keep the historical prepared matrices used in the analysis when reproducing the reported results.

The analysis was run in Windows R 4.6.2 (ucrt), using methylclock 1.18.0, lme4 2.0-6, lmerTest 3.2-1 and clubSandwich 0.7.0. See [Package_Versions.csv](Execution_Records/Package_Versions.csv) for the recorded environment.

## Start here

Set the R working directory to the repository root or set **KAGE_CODE_DIR** to its absolute path. Place **Input_20261116** beside the repository. For another input location, set **KAGE_BUNDLE** to the directory containing **Input_20261116**. Run each script in a fresh R session and follow the module order within each script.

| Order | Script | Output |
|---|---|---|
| 1 | 00_Preflight.R | R and package checks |
| 2 | 90_Full_Legacy_Analysis_From_Raw.R | Historical baseline and KoGES reference objects |
| 3 | 02_Corrected_TCGA_From_Raw.R | TCGA specimen selection and clock scores |
| 4 | 03_Analyse_TCGA_Three_Scenarios.R | Main TCGA, paired and sensitivity results |
| 5 | 04_Export_Manuscript_Tables.R | Tables 1–2 and S1–S7 |
| 6 | 05_Draw_Figures_1_2_3_S1.R | Figures 1–3 and S1 |
| 7 | 06_Draw_FigureS2_KoGES.R | Figure S2 |
| 8 | 08_Collect_Final_Outputs.R | Numbered submission tables and figures |

Figure scripts generate vector PDF and 1200 dpi TIFF. Analysis outputs and intermediate files are created locally.

## Citation and license

[CITATION.cff](CITATION.cff) identifies the software author and [.zenodo.json](.zenodo.json) provides matching Zenodo metadata. Cite the software release [v1.0.1](https://github.com/shiroyuki5235/KoGES_TCGA_Epigenetic_Clocks/releases/tag/v1.0.1) using its version DOI [10.5281/zenodo.24787195](https://doi.org/10.5281/zenodo.24787195).

The [MIT License](LICENSE) covers original code and documentation contributed by the repository author. Upstream code and data retain their original rights and terms. See [DATA_SOURCES.md](DATA_SOURCES.md) for attribution.
