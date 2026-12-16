**English** | [中文](known-issues.zh-CN.md)

# Known Issues and Planned Improvements

[Back to project home](../README.md) · [Running conventions](usage.md)

This round of work focused on directories and documentation. The problems below come from a static review of the repository contents. They do not mean that the complete analysis has been run, nor that the external data or services are currently available.

## Script limitations

- The download script reads the list line by line without skipping comments or blank lines; it uses `tar -av *.zip`, so the ZIP extraction step needs fixing; it may still print a success message after a failed download or rename.
- The download list has no full Arabidopsis protein entry matching the DNA / GFF files; `ath.galt.pep` is a query sequence and cannot replace the full Arabidopsis protein file.
- The identification script defaults to GALT / PF01762 and a BLAST E-value of `10`, and uses the intersection of HMM and BLAST IDs. These are the original case-study parameters; re-evaluate them when switching to another family.
- The identification script ends with `rm *.zip`; the output directory must exist beforehand; the script lacks complete failure handling and empty-input checks.
- Both versions of the R plotting scripts use fixed file names and try to install missing dependencies; the repository does not include `ggmotif_0.2.1.tar.gz`, which the installation logic requires.
- The GFF conversion script truncates IDs at the dot and appends `.1`, sorts by the type column, and derives the length table from coordinates. These assumptions must be checked against the target annotation format and the requirements of downstream tools; it is not a general-purpose converter.
- `identification.zip` is a historical snapshot. Its internal scripts have the same old limitations, and it is not automatically updated with the source code.

## Tutorial content still to be completed

- The cis-acting element chapter lacks the results-processing section; the collinearity chapter is not finished.
- The old Python environment example in the collinearity chapter needs to be re-verified against the target software versions.
- The RNA-seq chapter mainly uses an existing expression matrix. The number of columns in the filtered BLAST output needs to match the two-column mapping table expected by the later R code, and sample descriptions and the basis for matching filters should be added.
- Protein interaction and 3D structure prediction currently appear only as plans.
- External download links, online service status, installation steps on each platform and the complete workflow all need to be reproduced and verified separately.

## Suggested order of next steps

1. Fix the download, extraction, failure exit and archive-cleanup logic, and add input checks.
2. Replace hard-coded parameters such as family names, thresholds and file paths with explicit configuration.
3. Verify single-species identification and plotting with a small example, and record the software and data versions.
4. Finish the unfinished chapters, then carry out cross-platform verification of the complete workflow.
