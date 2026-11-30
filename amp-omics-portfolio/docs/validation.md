# Validation and responsible interpretation

## What the tests establish

The test suite checks software behavior on artificial fixtures: pair completeness, unique identifiers, missingness handling, tied ranks, pattern counting, rank correlation and overwrite protection. The CI workflow repeats Python tests and the demo on two supported Python versions. These are not biological validation tests.

## Assumptions and decisions

| Decision | Rationale | Limitation |
|---|---|---|
| Explicit ID joins | Traceable evidence integration | Unresolved annotations require review |
| Conservative exposure classes | Avoid unsupported direct-contact assignments | Non-classical secretion may be missed |
| Multiple protease evidence fields | Distinguish review from supported entries | Homology and domains do not establish catalytic activity |
| Keep contrast-specific expression | Preserve experimental context | RNA abundance is not enzyme activity |
| Keep virulence separate | A phenotype does not establish AMP binding | Host and strain transfer require review |
| Explicit pattern rule provenance | Avoid inventing enzyme preferences | Simple pattern counts are not cleavage probabilities |
| Reference-based scaling | Avoid prospective measurements in scaling | Calibration classes are outcome-informed; small samples are unstable |
| Equal domain weights | Transparent illustrative comparison | Not learned or validated weights |
| Missing and constant feature exclusion | Avoid artificial zeros and division by zero | Feature availability changes model scope |
| No exact predicted IC50 | Avoid unjustified extrapolation | Output is relative reference similarity only |

## What remains outside the demonstration

Real data retrieval, raw-read processing at scale, tool-specific adapters, complex gene mapping, kinetic cleavage models, structural accessibility, field efficacy, calibration on independent peptides, and prospective biological validation are outside the tested core. Runtime varies with dataset size, tool, database and compute resources. The generic tool runner and pipeline metadata capture elapsed time; no historical runtime estimates or research results are included.

Reference recovery is in-sample because reference labels define the centroids. It is not an unbiased validation metric. A future study should predefine features and evaluate them on independently measured outcomes, retain inactive and censored observations, and group near-duplicate sequences in validation splits. Compare to simple baselines and report coverage and uncertainty. Do not treat descriptive Spearman rho, a structural QC pass or a distance margin as prediction accuracy.

## Release hygiene

Do not commit secrets, environment dumps containing credentials, private references, assay files, internal source code or reports. Keep authorized data outside Git. Inspect the complete staging list before publication. This repository is an independently implemented educational demonstration and does not imply employer endorsement or permission to publish any employment-related material.
