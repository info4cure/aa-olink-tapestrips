# Scalp tape-strip proteomics in alopecia areata

Version 0.1.0 of the code and frozen aggregate inputs for Figures 1 and 2 of
*Detectability and transcriptomic context of scalp tape-strip proteins in alopecia areata*.

## Reproduce the figures

Run from the root of this release with Docker Desktop or Docker Engine.

```bash
docker build --tag aa-olink-tapestrips:0.1.0 .
mkdir -p reproduced
docker run --rm --network none   --mount "type=bind,source=$PWD/reproduced,target=/out"   aa-olink-tapestrips:0.1.0
```

With a local Python 3.12 environment, install `requirements.txt` and run
`python tools/reproduce.py reproduced`. Each run requires a fresh or empty
output directory. Container execution after the image build needs no network.
The image build needs access to the Python base image and pinned wheels.

The workflow checks the archive checksums, recomputes 28 model–contrast
profiles for each of the 92 assays from frozen model estimates, regenerates
the baseline detectability figure and ternary figure in PDF, PNG, SVG and
TIFF, and compares the two generated ternary tables with the reference
tables. Numeric comparisons use a tolerance for the published precision.
`reproducibility_report.json` records the resulting counts and checks.

## Input data and scope

| File | Content |
| --- | --- |
| `S1_olink_long.tsv` | Aggregate coefficients, confidence intervals, P values and within-model FDR values across the core protein models |
| `S2_MaxLOD.tsv` | Baseline counts above MaxLOD by assay and diagnosis |
| `S3_tape_RNA_protein.tsv` | Aggregate tape-strip RNA and Olink effects for the cross-modality comparison |
| `S12_occipital_sensitivity.tsv` | Aggregate results for the occipital-only analysis |
| `S14_followup_response.tsv` | Aggregate response-group contrasts |
| `reference/` | Frozen ternary tables for comparison |

The package starts from frozen assay-level summaries. Refitting the original
protein models and reconstructing the single-cell maps require institutional
inputs beyond this release. The archive excludes participant-level NPX,
clinical worksheets, cell-level data and the manuscript.

Public transcriptomic sources are available at
https://doi.org/10.17632/tv4kjwczty.2 and
https://doi.org/10.1007/s13555-025-01471-6.

## Citation

Use the version-specific Zenodo DOI when the record is published.
`CITATION.cff` contains the author list and release version.
