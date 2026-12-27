# Evaluating language models on radiotherapy questions

[Data dictionary](data/README.md) · [Reference figures](figures/) · [Run the analysis](run.R)

How often does an instruction change a model’s answer, and how often does retrieval correct an error? This repository contains the recorded answers and R code for Figures 2–6. Ten model versions answered the same **1,175 multiple-choice questions** under three instruction conditions. Three of those models also took part in a paired evaluation of retrieval-augmented generation (RAG).

[![Figure 2. Accuracy by instruction condition, with paired gains and confidence intervals.](figures/preview.png)](figures/Figure_2.pdf)

## Reproduce the figures

Use **R 4.2 or later**. Run these commands from the directory containing `run.R`.

```sh
Rscript --vanilla run.R --install
Rscript --vanilla run.R --check
Rscript --vanilla run.R
```

- `--install` installs missing R packages from CRAN. Skip it if the packages are already available.
- `--check` verifies both CSV files, the study design, answer scoring and all 3,525 links between the tables. It uses only R and `digest`.
- The last command renders all five figures. To select figures, use `Rscript --vanilla run.R 2 6`. In RStudio, `source("run.R")` renders all five.

Output goes to `results/Figure_2/` through `results/Figure_6/`. Each directory receives a PDF and a 600 dpi TIFF. Figure 5 also exports panels a–f, 14 CSV tables and `sessionInfo.txt`. Rerunning an analysis replaces the corresponding generated files. The reference figures stay in `figures/`.

## Figure guide

| Figure | Analysis | Input | Reference files |
| :--- | :--- | :--- | :--- |
| [2](R/Figure_2.R) | Accuracy and paired gains across instruction conditions | [Master](data/master.csv) | [PDF](figures/Figure_2.pdf) · [TIFF](figures/Figure_2.tiff) |
| [3](R/Figure_3.R) | Unchanged options, corrections and new errors | [Master](data/master.csv) | [PDF](figures/Figure_3.pdf) · [TIFF](figures/Figure_3.tiff) |
| [4](R/Figure_4.R) | Stem length and polarity under no instruction | [Master](data/master.csv) | [PDF](figures/Figure_4.pdf) · [TIFF](figures/Figure_4.tiff) |
| [5](R/Figure_5.R) | Tumor categories, knowledge domains and consensus difficulty under no instruction | [Master](data/master.csv) | [PDF](figures/Figure_5.pdf) · [TIFF](figures/Figure_5.tiff) |
| [6](R/Figure_6.R) | Paired RAG comparisons, corrections and residual errors | [RAG](data/rag.csv) | [PDF](figures/Figure_6.pdf) · [TIFF](figures/Figure_6.tiff) |

## Reading the results

**Instruction comparison.** Of 11,750 answers per condition, 9,135 were correct without an instruction (77.74%), 9,420 with a Chinese instruction (80.17%) and 9,530 with an English instruction (81.11%). Figure 2 averages the Chinese and English scores with equal weight. Figure 3 counts any change of option, including a switch between two wrong answers.

**Retrieval comparison.** Among 3,525 paired observations, 2,765 answers were correct without RAG (78.44%) and 3,272 with RAG (92.82%). Retrieval coincided with 556 corrections and 49 new errors, a net gain of 507 correct answers. The original English responses are a separate baseline. They differ from the no-RAG responses in 23 choices.

## Scope and environment

The scripts analyze saved choices. They make no model calls and require no API keys. The exports include the answer key, item metadata and selected options. Question text, full prompts, retrieved documents and inference logs are outside this release. Figure 4 uses the recorded `stem_chars` values.

Tested on macOS with R 4.2.3, `digest` 0.6.39, `ragg` 1.2.7, `systemfonts` 1.3.2, `mgcv` 1.8-42, `lme4` 1.1-35.1 and `Matrix` 1.6-4. The PDF device is Quartz on supported Macs and Cairo elsewhere. The scripts prefer Arial, then Liberation Sans, then the system sans-serif font. Figure 2 is an R redraw of a Matplotlib original. Fonts and graphics devices can affect spacing and rendering.

The [data dictionary](data/README.md) explains the recorded model labels, the fields used for matching across files, and the validation checks.
