# Data sources and reuse

| Input | Source and role |
|---|---|
| TCGA tissue DNA methylation and clinical information | TCGA and the [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/). The manuscript records retrieval of HumanMethylation450 data on July 27, 2021, using TCGAbiolinks 2.20.1. The corrected clock calculation uses the prepared 450K tissue matrices and associated clinical information. The primary models use the selected 15 projects. |
| KoGES blood methylation and participant information | Data accessed under applicable biobank and institutional approvals. Blood data from 2,371 eligible participants supply the supplementary reference. |
| Legacy baseline inputs and array annotation | The historical pipeline expects prepared TCGA 27K files and the [GPL13534 annotation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13534) in addition to the primary-analysis inputs. |

[Input_File_List.csv](Input_File_List.csv) gives the expected local names under **Input_20261116**. These are prepared input files. The inventory does not identify an interchangeable current GDC snapshot, and the corrected clock calculation does not repeat upstream array normalization or batch correction. Reproduction requires authorized copies of the corresponding prepared inputs.

The software repository contains the input inventory, software environment and sample-handling configuration. Access to individual-level data is governed by the original repositories and approvals. Consult the applicable data access terms and cite the original sources when reusing any data.

The KoGES preprocessing in **90_Full_Legacy_Analysis_From_Raw.R** retains its [upstream Gim Lab source attribution](https://github.com/vitastarz-jpg/gimlab/blob/c40a6e2e8d71511460879454add86a0accb66eff/KoGES_Processing/Loading_KoGES_Epid.R). The MIT notice covers original contributions in this repository. It grants no rights to upstream material beyond the applicable original terms.
