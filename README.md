# PD-L1 structural bioinformatics final assignment

Danila Zolotarev, ITMO Structural Bioinformatics. Analysis code is available in the [public GitHub repository](https://github.com/danila-zol/structural-bioinformatics-coursework-itmo).

Start with [the manuscript PDF](submission/ISBR_Zolotarev_ResearchArticle.pdf), [supporting information](submission/ISBR_Zolotarev_SupportingInformation.pdf), and [the submission checklist](submission/submission-checklist.md). The study targets the **Research Article** category.

## Research question and result

What does the inherited CD274 c.682+1G>A splice outcome remove outside its receptor-binding domain? Public sequence reconstruction reproduces p.Gly177_Pro227del. Auditing seven chains from four experimental ectodomain entries finds removal of 76.7–78.1% of native C2-domain contacts at 5 Å, three glycosylation sites and one native disulfide partner, while retaining all mapped human receptor-contact residues in the encoded sequence. Matched-length positional controls show that this damage is not unique to the patient interval. These are reference-structure measurements, not a predicted mutant fold or new proof of causality.

The patient association and functional experiments are from Johnson et al., *J Exp Med* 2024, DOI [10.1084/jem.20231704](https://doi.org/10.1084/jem.20231704). The manuscript draws on four prior PD-L1 presentations, methods from the WNT1 homework, and two other students' seminar sources.

## Contents

- `submission/`: final article and supplementary PDFs; local cover-letter draft; submission checklist; review and response templates.
- `manuscript/`: editable LaTeX article, supplement and verified reference metadata.
- `data/raw/`: public input snapshots, metadata and URL/SHA-256 manifest. Literature sources include primary full-text XML and abstracts; failed retrievals are separately preserved in logs.
- `data/processed/`: reconstructed canonical/deletion FASTA and reference index.
- `results/`: numerical CSVs, JSON summaries, citation order, manuscript counts and validation reports.
- `figures/`: four main figures and one supporting figure in PNG, PDF and editable SVG.
- `scripts/`: complete analysis, figures, PDF builds and independent verification.
- `environment.yml`, `conda-linux-64.lock.txt`: portable dependency specification and exact Linux package URLs.
- `course_materials/`: selectively extracted local course files and searchable seminar text; original zip archives remain unchanged. These third-party course materials are excluded from the reproducibility archive.

## Build the manuscript PDF

Install `latexmk` and pdfLaTeX with the LaTeX base, recommended and extra packages and
recommended fonts (for example, `latexmk texlive-latex-base texlive-latex-recommended
texlive-latex-extra texlive-fonts-recommended tex-gyre` on Debian or Ubuntu). From the project root,
with the PDF figures already available in `figures/`, run:

```bash
mkdir -p .cache/latex
latexmk -pdf -outdir=.cache/latex manuscript/article.tex
```

The result is `.cache/latex/article.pdf`. The full workflow below regenerates the figure
PDFs and writes the compiled article and supporting PDF to `submission/`.

## Reproduce using the installed conda environment

```bash
conda activate "$PWD/.conda/envs/pdl1"
bash scripts/run_all.sh
```

The script uses that environment directly even without activation. To use a different environment, set `PDL1_PYTHON=/absolute/path/to/its/bin/python`.

Create an equivalent environment on another Linux machine:

```bash
conda create -y -p ./.conda/envs/pdl1 --file conda-linux-64.lock.txt
bash scripts/run_all.sh
```

For another platform, create from `environment.yml` and set `PDL1_PYTHON` if the prefix differs. Install the LaTeX tools above on the system running the workflow. The supporting information uses DejaVu fonts, which are also available in the conda environment. Frozen cached inputs make `run_all.sh` entirely local. The optional `scripts/fetch_inputs.py` restores missing inputs and never replaces an existing snapshot; TLS validation remains enabled. Network environments using a private CA may require `SSL_CERT_FILE` pointing at a trusted CA bundle. Initial exploratory download scripts are retained for provenance, but `fetch_inputs.py` and the manifest are the supported restoration path.

The main analysis takes seconds and about 310 MB peak memory; the whole rerun, including image/document generation and verification, should take under two minutes. The environment and package cache require a few GB. The reproducibility zip excludes both, the original course zips and extracted third-party course material.

## Verification and limits

`scripts/validate_analysis.py` independently reconstructs the sequence and checks the principal contact counts by brute-force distance matrices, separate from the spatial-tree implementation. It also verifies interface retention, positional controls, coverage and confidence bands. `scripts/validate_submission.py` checks frozen-input hashes, citation completeness, word/display limits, software versions, expected numerical statements and PDF content. PDF page previews are kept in `.cache/pdf-preview/` for local quality control.

The manuscript cites 4Z18 by its dataset accession and identifies the Rao et al. source as a preprint. The ClinVar assertion derives from the published study. Results are reported descriptively across crystal copies.
