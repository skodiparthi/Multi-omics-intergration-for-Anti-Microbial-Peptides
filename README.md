# Multi-Omics Integration for Antimicrobial Peptide Prioritization

## Project Overview

An interpretable computational bioinformatics framework integrating genomics, protein annotation, transcriptomics, subcellular localization, protease specificity, virulence evidence, and statistical calibration to support antimicrobial peptide (AMP) prioritization.

The project demonstrates how heterogeneous biological datasets can be integrated into a reproducible analytical framework to investigate pathogen susceptibility, peptide characteristics, potential degradation mechanisms, and relative peptide activity.

The workflow emphasizes explainable computational modeling, evidence-driven decision-making, biological interpretation, and reproducibility.

---

## Objectives

- Develop a scalable framework for integrating multi-omics datasets.
- Characterize antimicrobial peptides using physicochemical and sequence-derived features.
- Identify biologically relevant pathogen-associated proteases.
- Integrate infection-stage transcriptomics with protein localization and virulence evidence.
- Investigate potential peptide–protease interactions.
- Establish an interpretable statistical calibration framework.
- Prioritize peptide candidates using reference-profile similarity.
- Generate reproducible analytical outputs with quality control and traceable evidence.

---

## Pipeline Architecture

```mermaid
flowchart TD
    A[AMP Inventory] --> B[Peptide Feature Extraction]
    C[Reference Genome and Proteome] --> D[Gene-Protein Mapping]
    D --> E[Secretome and Localization]
    E --> F[Protease Identification]
    G[RNA-seq Data] --> H[Differential Expression]
    I[Virulence Evidence] --> J[Multi-Omics Integration]
    F --> J
    H --> J
    J --> K[Protease Specificity Analysis]
    B --> L[Statistical Calibration]
    K --> L
    L --> M[Reference Profile Modeling]
    M --> N[Relative AMP Prioritization]
    N --> O[Reporting and Quality Control]
    J --> O
```

---

## Computational Workflow

### 1. AMP Inventory and Sequence Characterization

Establish a structured peptide inventory and distinguish experimentally measured activity from computational predictions.

Sequence-derived features include:

- Peptide length
- Molecular weight
- Net charge
- Isoelectric point
- Hydrophobicity
- Aromaticity
- Cysteine content
- Amino acid composition
- Instability index

Peptide sequences are validated before downstream processing.

### 2. Reference Genome and Proteome Integration

Integrate reference protein sequences and genome annotations through consistent gene and protein identifiers.

This establishes the foundation for connecting functional annotations, protein localization, transcriptomic expression, and virulence information.

### 3. Secretome and Protein Accessibility

Integrate secretion signals, membrane topology, and subcellular localization evidence to classify proteins according to their potential extracellular accessibility.

This layer distinguishes:

- Extracellular proteins
- Surface-associated proteins
- Membrane-associated proteins
- Intracellular proteins
- Proteins with unresolved localization

### 4. Protease Identification and Functional Characterization

Integrate protein annotation, sequence homology, catalytic information, and conserved domain evidence to identify putative proteases.

The framework accommodates evidence from resources such as MEROPS and InterPro.

Protease candidates are evaluated according to annotation confidence, localization, and potential biological relevance.

### 5. RNA-seq and Differential Expression Analysis

Integrate infection-associated transcriptomic data to investigate temporal changes in pathogen gene expression.

The RNA-seq workflow supports:

- Sample metadata validation
- Count-based filtering
- Differential expression analysis
- Log2 fold-change estimation
- Multiple-testing correction
- Infection-stage comparisons
- Gene-to-protein expression mapping

An optional DESeq2 implementation is provided in R.

### 6. Virulence Evidence Integration

Incorporate curated virulence observations and genotype–phenotype associations to contextualize pathogen proteins.

Virulence evidence is maintained separately from computational predictions to avoid unsupported causal interpretations.

### 7. Multi-Omics Evidence Integration

Combine protein-level information across multiple evidence layers:

| Evidence layer | Biological relevance |
|---|---|
| Genomic annotation | Protein identity and function |
| Localization | Potential accessibility |
| Protease annotation | Possible proteolytic function |
| Transcriptomics | Infection-associated expression |
| Virulence | Contribution to pathogenicity |
| Peptide properties | Intrinsic sequence characteristics |
| Specificity patterns | Potential sequence-level interactions |

The integrated evidence framework preserves missing information, uncertainty, and contradictory observations.

### 8. Protease Specificity Analysis

Demonstrate configurable sequence-pattern analysis to characterize potential peptide–protease interactions.

The framework distinguishes internal sequence patterns from terminal residue features.

Sequence-derived susceptibility features are treated as computational hypotheses rather than experimentally established cleavage probabilities.

### 9. Statistical Calibration

Use experimentally characterized reference profiles to investigate relationships between peptide features and measured activity.

The calibration framework incorporates:

- Spearman rank correlation
- Reference-based feature normalization
- Grouped feature domains
- Reference centroid construction
- Root-mean-square distance calculations
- Relative activity-class similarity
- Rank and tie handling

Spearman correlation evaluates whether peptide feature ordering agrees with experimentally observed activity ordering.

### 10. Relative Peptide Prioritization

Compare candidate peptide profiles against predefined reference classes:

- Strong-reference-like
- Intermediate-reference-like
- Weak-reference-like

The framework combines selected feature domains using interpretable reference-profile distances.

Smaller distances indicate greater similarity to the corresponding reference profile.

The method does not produce an experimentally validated IC50 estimate or a probability of antimicrobial activity.

### 11. Quality Control and Reproducibility

Automated quality-control procedures include:

- Input schema validation
- Duplicate identifier detection
- Missing-value assessment
- Gene–protein mapping validation
- Evidence integration checks
- Rank consistency checks
- Execution timestamps
- SHA-256 file checksums
- Automated software testing

---

## Technologies and Tools

| Category | Technologies |
|---|---|
| Programming | Python, R, Bash |
| Scientific computing | NumPy, Pandas, SciPy |
| Sequence analysis | Biopython |
| Transcriptomics | DESeq2 |
| Protein annotation resources | MEROPS, InterPro |
| Virulence resources | PHI-base |
| Reference resources | NCBI Datasets |
| Environment management | Conda, pip |
| Software testing | Pytest |
| Version control | Git, GitHub |
| Continuous integration | GitHub Actions |
| Reproducibility | SHA-256, execution logs, structured metadata |

External biological tools and databases are supported through documented input formats and optional workflow templates. They are not bundled with the repository.

---

## Repository Structure

```text
.
├── README.md
├── pyproject.toml
├── environment.yml
├── .gitignore
│
├── src/
│   └── amp_omics/
│       ├── __init__.py
│       ├── inventory.py
│       ├── evidence.py
│       ├── specificity.py
│       ├── calibration.py
│       ├── io.py
│       └── cli.py
│
├── workflow/
│   ├── reference_crosswalk.py
│   ├── deseq2.R
│   └── run_tool.py
│
├── examples/
│   └── generate_demo.py
│
├── tests/
│   └── test_pipeline.py
│
├── docs/
│   ├── pipeline.md
│   ├── data_contracts.md
│   ├── external_tools.md
│   └── validation.md
│
└── .github/
    └── workflows/
        └── ci.yml
```

---

## Installation and Execution

### Requirements

- Python 3.10 or later
- Linux or macOS
- Conda (optional)
- R and DESeq2 (optional transcriptomics workflow)

### Create the Python Environment

```bash
python3 -m venv .venv

source .venv/bin/activate

python -m pip install -e '.[dev]'
```

### Generate Demonstration Data

```bash
python examples/generate_demo.py --out example_data
```

### Execute the Pipeline

```bash
amp-omics \
    --input example_data \
    --output outputs/demo
```

### Run Automated Tests

```bash
pytest -q
```

### Optional Conda Environment

```bash
conda env create -f environment.yml

conda activate amp-omics-demo

pip install -e .
```

---

## Analytical Outputs

The workflow generates:

- Peptide physicochemical feature tables
- Experimental evidence inventories
- Integrated protein-level evidence tables
- Infection-contrast-level evidence
- Sequence-pattern susceptibility features
- Descriptive statistical calibration results
- Reference-profile distances
- Relative candidate rankings
- Quality-control summaries
- Human-readable analytical reports
- Runtime and provenance metadata
- Input and output checksums

The demonstration report is available at:

```text
outputs/demo/report.md
```

---

## Scientific Assumptions and Limitations

- Predicted extracellular localization does not establish experimental protein secretion.
- Transcript abundance does not necessarily reflect active protein concentration.
- Protease homology does not establish identical substrate specificity.
- Sequence-derived susceptibility features do not represent cleavage probabilities.
- Virulence evidence does not independently establish peptide-target interactions.
- Correlation does not establish biological causation.
- Reference-profile similarity is not equivalent to experimentally validated antimicrobial activity.
- Independent experimental validation is necessary before biological conclusions can be established.

---

## Future Development

- Expanded peptide activity datasets
- Integration of experimentally inactive peptide examples
- Protein structure and accessibility analysis
- Comparative genomics and orthology integration
- Temporal transcriptomic modeling
- Experimental proteomics integration
- Peptide stability and degradation modeling
- Sensitivity analysis and uncertainty quantification
- Leakage-aware machine learning evaluation
- Independent biological validation

---

## Documentation

- [Pipeline Architecture and Decision Logic](docs/pipeline.md)
- [Input Data Formats](docs/data_contracts.md)
- [External Tools and RNA-seq Integration](docs/external_tools.md)
- [Validation and Scientific Limitations](docs/validation.md)

---

## Scientific Resources

- [NCBI](https://www.ncbi.nlm.nih.gov/)
- [MEROPS](https://www.ebi.ac.uk/merops/)
- [InterPro](https://www.ebi.ac.uk/interpro/)
- [PHI-base](https://www.phi-base.org/)
- [Biopython](https://biopython.org/)
- [DESeq2](https://bioconductor.org/packages/DESeq2/)
- [SciPy](https://scipy.org/)

---

## Project Scope

This repository is an independent, AI-assisted portfolio implementation demonstrating multi-omics integration, scientific software engineering, statistical calibration, and computational peptide research.

All bundled demonstration datasets are fictional. No proprietary experimental measurements, confidential peptide sequences, or internal research results are included.

The Python integration workflow is executable. External biological-tool integrations and the optional R workflow are provided as templates and require separate installation and validation.

---

## Author

Sri Varsha Kodiparthi
