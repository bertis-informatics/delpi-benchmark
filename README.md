# DelPi Benchmark

Reproducible benchmark analysis for the DelPi study. This repository contains all the code and analysis scripts used to evaluate DelPi's performance against other peptide identification tools.


### Tools Compared

| Tool Name | Version | Search Mode | Repository |
|-----------|---------|-------------|------------|
| DIA-NN | v2.6.0 | DIA | [github.com/vdemichev/DiaNN](https://github.com/vdemichev/DiaNN) |
| AlphaDIA | v2.1.3 | DIA | [github.com/MannLabs/alphadia](https://github.com/MannLabs/alphadia) |
| DIA-BERT | v1.1.1 | DIA | [github.com/guomics-lab/DIA-BERT](https://github.com/guomics-lab/DIA-BERT) |
| MS-GF+ | v2024.03.26 | DDA | [github.com/MSGFPlus/msgfplus](https://github.com/MSGFPlus/msgfplus) |
| Sage | v0.14.7 | DDA | [github.com/lazear/sage](https://github.com/lazear/sage) |
| MSFragger-DDA+ | v4.1 | DDA | [github.com/Nesvilab/FragPipe](https://github.com/Nesvilab/FragPipe) |
| CHIMERYS | - | DDA | - |
| DelPi | v1.2.0 | DIA & DDA | [github.com/bertis-informatics/delpi](https://github.com/bertis-informatics/delpi) |

For the WWA comparison, the MSFragger-DDA+ and CHIMERYS results are reused from Figures 4a and 4b of the [MSFragger-DDA+ study (Nat. Commun., 2025)](https://www.nature.com/articles/s41467-025-58728-z); they were not rerun for this benchmark.

## Datasets

| Name | Acquisition | Species | Entrapment | Instrument | Repository ID | Reference |
|------|-------------|---------|------------|------------|---------------|-----------|
| Global proteomics (dilution series) | DIA | Mouse, Yeast | Arabidopsis | Q Exactive HF | [PXD034709](https://www.ebi.ac.uk/pride/archive/projects/PXD034709) | [Lou et al., Nat. Commun., 2023](https://doi.org/10.1038/s41467-022-35740-1) |
| Single cell | DIA | Human | Arabidopsis | Astral | [PXD049412](https://www.ebi.ac.uk/pride/archive/projects/PXD049412) | [Bubis et al., Nat. Methods, 2025](https://doi.org/10.1038/s41592-024-02559-1) |
| Neat Plasma | DIA | Human | Arabidopsis | Astral | [PXD060573](https://www.ebi.ac.uk/pride/archive/projects/PXD060573) | [Beimers et al., J. Proteome Res., 2025](https://pubs.acs.org/jprobs/article/24/6/3074/3760904/Technical-Evaluation-of-Plasma-Proteomics) |
| Phosphoproteomics | DIA | Mouse | Yeast | Astral | [MSV000093613](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?task=MSV000093613) | [Lancaster et al., Nat. Commun., 2024](https://doi.org/10.1038/s41467-024-51274-0) |
| Global proteomics (CPTAC COAD) | DDA | Human | Arabidopsis | Q-Exactive Plus | [PDC000109](https://pdc.cancer.gov/pdc/study/PDC000109) | [Vasaikar et al., Cell, 2019](https://doi.org/10.1016/j.cell.2019.03.030) |
| TMT Phosphoproteomics (CPTAC-LUAD) | DDA | Human | Arabidopsis | Fusion Lumos | [PDC000149](https://pdc.cancer.gov/pdc/study/PDC000149) | [Gillette et al., Cell, 2020](https://doi.org/10.1016/j.cell.2020.06.013) |
| HeLa NCE series | DDA | Human | Shuffled | Exploris 480 | [PXD037533](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD037533) | [Searle et al., J. Proteome Res., 2023](https://doi.org/10.1021/acs.jproteome.2c00672) |
| Wide window acquisition | DDA | Human | - | Exploris 480 | [PXD037527](https://www.ebi.ac.uk/pride/archive/projects/PXD037527) | [Truong et al., Angew. Chem. Int. Ed. Engl., 2023](https://onlinelibrary.wiley.com/doi/epdf/10.1002/anie.202303415) |


## Setup with Conda

**Prerequisites:** [Anaconda](https://www.anaconda.com/download) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html) must be installed.

```bash
# Clone the repositories
git clone https://github.com/bertis-informatics/delpi-benchmark.git
git clone https://github.com/bertis-informatics/delpi.git

# Create conda environment with Python 3.12
conda create -n delpi-benchmark python=3.12 -y

# Activate the conda environment
conda activate delpi-benchmark

# Install DelPi in development mode
cd delpi
pip install -e .
cd ..

# Install benchmark package in development mode
cd delpi-benchmark
pip install -e .
```


## Benchmark Analysis Modules

### [`benchmark/benchmark_sensitivity.py`](benchmark/benchmark_sensitivity.py)

Generates per-dataset sensitivity summary TSVs and tool-overlap Venn diagrams, including diagrams at the plain-peptide level. Venn diagrams are generated for configured experiments other than the ablation analysis.

### [`benchmark/benchmark_lfq.py`](benchmark/benchmark_lfq.py)

Analyzes the 2023-LFQ dilution series. It compares protein-group FDP across mixture ratios and evaluates quantification using replicate CVs, quantifiable protein counts, and relative abundance error against the reference mixture. Results are written as a TSV report and figures.

### [`benchmark/benchmark_msfragger_ddaplus.py`](benchmark/benchmark_msfragger_ddaplus.py)

Compares DelPi with MSFragger-DDA+ and conventional MSFragger on five HeLa runs acquired at NCEs of 22–42% (PXD037533; Searle et al., 2023). It writes two TSV reports: target peptide counts per run, and target and entrapment protein groups with combined FDPs across the five runs. DelPi searched each run with a spectral library predicted at the NCE of that run. The MSFragger results are the published FragPipe v22.0 results of the [MSFragger-DDA+ study](https://www.nature.com/articles/s41467-025-58728-z); they were not rerun for this benchmark.

### [`benchmark/benchmark_wwa.py`](benchmark/benchmark_wwa.py)

Compares per-run peptide identification counts across injection times and isolation windows, then writes per-run and averaged TSV reports. It combines DelPi results with the published CHIMERYS and MSFragger-DDA+ results from Figures 4a and 4b of the [MSFragger-DDA+ study](https://www.nature.com/articles/s41467-025-58728-z) (PXD037527; Truong et al., 2023).

## Authors
* Jungkap Park <jungkap.park@bertis.com>
