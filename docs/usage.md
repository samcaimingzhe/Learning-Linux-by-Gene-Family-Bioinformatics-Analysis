**English** | [中文](usage.zh-CN.md)

# File Descriptions and Running Conventions

[Back to project home](../README.md) · [Learning path](learning-path.md) · [Known issues](known-issues.md)

## Preparing the analysis working directory

The repository folder holds the tutorial and scripts; the analysis working directory holds the downloaded data and results. Relative paths in the scripts are resolved from the current directory of the terminal, not from the folder where the script lives.

The commands below are run from the root of the cloned repository. They only prepare reference files and directories; they do not download genomes or run the analysis:

```bash
REPO_DIR="$(pwd)"
mkdir -p work/identification/{proteins,annotations,chromosomes,result,databases}
cp data/reference/PF01762.hmm work/identification/
cp data/reference/ath.galt.pep work/identification/proteins/
cp config/file_url.txt work/identification/
cd work/identification
```

`REPO_DIR` is only valid in the current terminal session. After opening a new terminal, set it to the actual absolute path of the repository.

Prepare the files for each species according to the download list and the tutorial, using the following names:

| Directory | Example file | Purpose |
| --- | --- | --- |
| `proteins/` | `md.all.pep` | All protein sequences of the target species |
| `proteins/` | `ath.galt.pep` | Arabidopsis GALT query sequences used in this tutorial |
| `annotations/` | `md.gff3` | Gene annotation for the matching version |
| `chromosomes/` | `md.chr` | Genome sequence for the matching version |
| Current directory | `PF01762.hmm` | HMM model used in this tutorial |

The original download script still has problems that need fixing, so it is not yet offered as a one-click entry point; see [Known issues](known-issues.md). Once the data and dependencies are ready, you can run the following in the working directory above:

```bash
bash "$REPO_DIR/scripts/shell/extract_family_proteins.sh"
```

Note: the existing identification script ends with `rm *.zip`, which deletes the ZIP files in the current working directory. Check that directory before running it, and do not run it in a directory that holds archives you want to keep. This documents the original behaviour; the organised version did not change the analysis scripts.

The main results are in `result/`: the search results for each species, the candidate IDs, the protein FASTA files, and the merged file `Merged.galt.simplified.pep`. This is a candidate set; you still need to check conserved domains and filter manually, as described in the tutorial.

## Script index

| Script | Inputs and working directory requirements | Output or function |
| --- | --- | --- |
| [download_and_process_data.sh](../scripts/shell/download_and_process_data.sh) | `file_url.txt` in the current directory; needs wget, gzip, tar and similar commands | Downloads, extracts and archives files under hard-coded names; known issues |
| [extract_family_proteins.sh](../scripts/shell/extract_family_proteins.sh) | The directory above; HMMER, BLAST+, SeqKit and shell text tools | Intersection of HMM and BLAST candidates, and merged protein sequences |
| [prot_analyzer.py](../scripts/python/prot_analyzer.py) | First argument is a protein FASTA; depends on Biopython | Tab-separated property table on standard output; error messages go to standard error |
| [transform_gff_len.py](../scripts/python/transform_gff_len.py) | Three arguments in order: input GFF, output GFF table, output length table; depends on pandas | A draft conversion for collinearity analysis; the ID and sorting logic needs review |
| [cd_motif_gene_1.0.R](../scripts/r/cd_motif_gene_1.0.R) | MEME, gene position, rename, domain and tree files in the plotting directory | Basic combined figure and individual plots |
| [cd_motif_gene_2.0.R](../scripts/r/cd_motif_gene_2.0.R) | Same as above; also uses the motif and domain filter lists at the top of the script | Filtered combined figure and individual plots |
| [col2circos.R](../scripts/r/col2circos.R) | `md.wgdi.gff` and `md.md.colgenes` in the current directory; depends on tidyverse | `for_circos.txt` in the current directory |

Python property analysis example (run from the actual analysis directory, replacing the input path):

```bash
python3 -m pip install biopython
python3 "$REPO_DIR/scripts/python/prot_analyzer.py" input.pep > protein_report.tsv
```

The R plotting script needs `meme.xml`, `Md.galt.cds.pos`, `Md.galt.mrna.pos`, `rename.id`, `cd.info` and `Md.renamed.galt.phb`. Run `Rscript "$REPO_DIR/scripts/r/cd_motif_gene_2.0.R"` in a directory that contains these files. The script tries to install missing R packages; `ggmotif_0.2.1.tar.gz` must be prepared separately, as the repository does not include it.

## Data and configuration index

| File | Description |
| --- | --- |
| [PF01762.hmm](../data/reference/PF01762.hmm) | Galactosyl_T HMM model used in the tutorial; the file header records the version |
| [ath.galt.pep](../data/reference/ath.galt.pep) | Arabidopsis reference proteins used in the tutorial |
| [Example data directory](../data/examples/) | Candidate IDs from three rounds of filtering, the `rename.id` rename table and `hitdata.txt` domain results |
| [file_url.txt](../config/file_url.txt) | Original download list, including group annotations and blank lines |
| [collinearity.conf](../config/collinearity.conf) | Collinearity configuration template; path fields must be replaced with your own |
| [identification.zip](../identification.zip) | Old example snapshot with the original scripts and macOS metadata; kept for comparison |

## Path migration notes

The `.sh`, `.py` and `.R` files in the original root directory were moved into `scripts/shell/`, `scripts/python/` and `scripts/r/` respectively; reference sequences and models were moved into `data/reference/`; example results into `data/examples/`; the download list and collinearity configuration into `config/`.

The README, the full tutorial and the old archive remain in the root directory. The GitHub raw download paths in the tutorial were updated to match the new file locations. These new URLs only work once the reorganised version is published on GitHub; for local use, copy the files directly from the directories above.
