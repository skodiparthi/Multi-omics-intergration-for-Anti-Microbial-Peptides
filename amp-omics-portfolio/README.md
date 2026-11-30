# Evidence-aware AMP prioritization

A reproducible bioinformatics portfolio demonstration integrating peptide sequence descriptors, protein annotation, subcellular localization, transcriptomics, virulence evidence and reference-profile comparison.

**Scope:** Independently written educational implementation. All bundled examples are fictional software fixtures, not biological measurements or proposed therapeutic peptides. No employer source code, internal datasets, real peptide sequences, rankings, reports or credentials are included. This is not a validated antimicrobial activity predictor.

## Scientific question

How can heterogeneous molecular evidence be organized into an interpretable analysis that distinguishes measured activity, computational hypotheses and unknowns? The workflow demonstrates how to integrate evidence at the protein level, calculate peptide descriptors, compare candidates to measured reference profiles, and preserve a traceable record of each decision.

## Architecture

```mermaid
flowchart TD
    A[Peptide catalog and assay inventory] --> B[Sequence descriptors and evidence audit]
    C[Reference proteins and gene crosswalk] --> D[Localization and protease annotations]
    E[RNA-seq counts and sample metadata] --> F[Differential expression]
    G[Curated virulence observations] --> H[Protein and contrast evidence integration]
    D --> H
    F --> H
    H --> I[Curated pattern evidence, when available]
    B --> J[Reference-profile comparison]
    I --> J
    J --> K[Relative similarity, uncertainty and report]
    H --> K
    K --> L[QC and input/output checksums]
```

## Run the demonstration

Python 3.10+ is required. On Linux or macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
python examples/generate_demo.py --out example_data
amp-omics --input example_data --output outputs/demo
pytest -q
```

Open `outputs/demo/report.md` for the human-readable summary. The workflow generates tabular evidence, descriptive correlations, reference-profile distances, structural QC, execution timestamps and SHA-256 checksums. Existing nonempty output directories are rejected to prevent accidental overwriting. Generated data and results are ignored by Git.

An optional Conda environment includes R and DESeq2:

```bash
conda env create -f environment.yml
conda activate amp-omics-demo
pip install -e .
```

## Implementation

| Module | Responsibility |
|---|---|
| `inventory.py` | Validate peptide records, compute Biopython descriptors, distinguish measured and unmeasured activity |
| `evidence.py` | Integrate normalized localization, homology, domain, expression and virulence evidence |
| `specificity.py` | Demonstrate pattern counting using explicitly supplied rule records; no real enzyme rules shipped |
| `calibration.py` | Compute descriptive Spearman rank associations and grouped reference-profile distances |
| `io.py` | Validate schemas and key uniqueness; generate file hashes |
| `cli.py` | Execute stages, write outputs, record runtime and provenance |
| `workflow/reference_crosswalk.py` | Resolve explicit CDS protein-to-gene identifiers against FASTA |
| `workflow/deseq2.R` | Optional count-based differential expression template |
| `workflow/run_tool.py` | Execute an external command with logged arguments, time and exit status |
| `examples/generate_demo.py` | Generate fictional input fixtures on demand |
| `tests/` | Verify joins, missing evidence, tied ranks, basic calculations and end-to-end execution |

The Python integration layer is runnable without external annotation servers or a real genome. External biological tools are **not bundled or automatically installed**; their results must be normalized into the documented CSV contracts. The optional R and external-tool examples require separate installation and biological review. They are templates rather than a reproduction of any previous production analysis.

## Analytical method

Each protein receives an exposure classification and a protease-support status based on supplied evidence. Transcriptomics is represented separately for each contrast. The workflow does not turn a missing localization or expression record into a negative observation. Virulence and expression provide biological context rather than automatic points.

For the educational calibration example, reference classes are supplied for measured peptides. Numeric features are scaled using the reference subset only. Within each feature domain, root-mean-square distance to the reference centroid is calculated. Domain distances are averaged with equal weights. Smaller distance means greater similarity to that reference profile. Equal distances produce tied ranks. The nearest class and distance to the strong reference are different outputs; the latter is used for display order.

Spearman correlation is computed on matched feature/activity pairs, with tied ranks handled by SciPy. It is descriptive and does not establish a mechanism. Pattern features are selected explicitly in configuration, never automatically selected from a tiny calibration sample. No cleavage probability, exact prospective IC50 or validated activity estimate is produced.

## Documentation

- [Pipeline walkthrough and decision logic](docs/pipeline.md)
- [Input data dictionary](docs/data_contracts.md)
- [External tools and RNA-seq integration](docs/external_tools.md)
- [Validation, assumptions and limitations](docs/validation.md)

## Reproducibility and release review

The repository contains code and fictional example-generation logic only. Store real datasets separately in `local_data/` and do not commit them. Review applicable ownership, confidentiality and third-party software/data licenses before adding materials or publishing a license. No blanket license is asserted here; select a license only after confirming the rights to distribute the code.

## Technical references

- Biopython: https://biopython.org/
- SciPy statistics: https://docs.scipy.org/doc/scipy/reference/stats.html
- DESeq2: https://bioconductor.org/packages/DESeq2/
- NCBI Datasets: https://www.ncbi.nlm.nih.gov/datasets/
- MEROPS: https://www.ebi.ac.uk/merops/
- InterPro: https://www.ebi.ac.uk/interpro/
- PHI-base: https://www.phi-base.org/

These references identify public methods and resources, not datasets included in this repository.
