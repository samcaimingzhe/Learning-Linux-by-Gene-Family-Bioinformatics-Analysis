**English** | [中文](README.zh-CN.md)

# Learning Linux by Gene Family Bioinformatics Analysis

This article is meant to guide graduate-thesis work on gene family analysis in bioinformatics.

The core teaching goal of this tutorial is to learn how to use Linux:

- If you do not want to touch programming, focus on the overall framework of the tutorial to see which core steps of a gene family analysis rely on other software.
- If you want to learn to analyse data with Linux, this tutorial will be very practical. It is especially suited to people who have experience with gene family analysis but are not familiar with Linux. You may know the full workflow of a gene family analysis, but have mostly used GUI software such as TBtools and MEGA12 and rarely run code yourself. This tutorial was made with you in mind.

The biggest feature of this tutorial is that it is beginner-friendly: we assume you have no programming background at all, whether in R, Python or Linux, and we start from the very basics. We explain each operation in great detail, step by step, because at the beginning of bioinformatics the hardest part is often not analysing the data but simply getting the software installed.

For the installation problem in particular, we teach several methods: the most traditional and most challenging approach of compiling software from source, and also Anaconda, the "housekeeper" for bioinformatics software, with which most tools can be deployed in two or three lines of code. When we write code we explain the design logic behind it, and when we choose files we explain why. In short, I have recorded and answered every question and problem I could think of that a beginner might run into.

This tutorial is written both for those who are just starting out and for the person I was back then, struggling alone. In the transitional period before AI had become widespread, I fumbled my way through the threshold of bioinformatics, slowly figuring out how to get started by searching the web and asking AI for help.

The tutorial contains no code-level innovation. All the basic code is easy to find. What I did is integrate the full gene family analysis workflow and, as far as possible, draw every visualisation in R (I have to say, R figures look really good).

I hope this small tutorial helps more people step through the door of bioinformatics. As a bioinformatics student, this is what I am proudest of.

### About the author
- Undergraduate: Horticulture, Nanjing Agricultural University
- Master's: MSc student in Bioinformatics, University of Copenhagen

## Reading guide

On your first visit, we suggest reading in this order:

1. [Full tutorial](A_Tutorial_For_Linux_Learning.md): the original detailed explanations and worked examples.
2. [Learning path and chapter index](docs/learning-path.md): find chapters by analysis stage, and see which parts are complete and which are still to be written.
3. [File descriptions and conventions](docs/usage.md): inputs and outputs of the scripts, dependencies and working directories.
4. [Known issues and planned improvements](docs/known-issues.md): before running anything, check the limitations of the examples and the parts not yet verified.

This repository uses the GALT gene family of plants such as apple as a case study, to learn Linux through real analysis. It is a teaching tutorial. Some steps require manual filtering, online tools or additional data, so it is not yet a one-click complete analysis pipeline.

## Repository layout

```text
.
├── README.md                          # Project introduction and navigation
├── A_Tutorial_For_Linux_Learning.md   # Full tutorial (the original entry point)
├── docs/                              # Learning path, usage notes, known issues
├── scripts/
│   ├── shell/                         # Download/organisation and family identification scripts
│   ├── python/                        # Protein property and GFF conversion scripts
│   └── r/                             # Structure plotting and Circos data conversion
├── config/                            # Data download list and collinearity config template
├── data/
│   ├── reference/                     # Reference proteins and HMM models
│   └── examples/                      # Example IDs, rename table and domain results
└── identification.zip                 # Retained old teaching archive
```

`data/` contains teaching reference files. It does not contain all the genome data needed to run the whole pipeline. We recommend keeping downloaded data and analysis results in a separate working directory; see the [usage conventions](docs/usage.md#preparing-the-analysis-working-directory) for how to set this up. The old archive is kept as is and does not automatically sync with the scripts in the directories.

## Content status

| Analysis stage | Current content |
| --- | --- |
| Linux basics, file formats, data retrieval and software installation | Detailed explanations available |
| HMM / BLAST identification of candidate proteins | Commands, batch scripts and reference data |
| Multiple sequence alignment, phylogeny and ID organisation | Worked examples available |
| Motifs, conserved domains and gene structure | Tutorial plus two versions of the R plotting scripts |
| Protein physicochemical properties | Python script available |
| Subcellular localisation | Entry point to online tools |
| RNA-seq expression display | Example using an existing expression matrix; does not include a full pipeline starting from raw sequencing data |
| Cis-acting elements, collinearity | Not yet completed |
| Protein interactions, 3D structure prediction | Planned, not yet developed |

The progress table describes material coverage only. It does not mean every command has been reproduced on every operating system or software version.
