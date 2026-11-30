# Pipeline walkthrough

This document explains the implementation to both computational and non-computational reviewers. Each stage preserves a defined unit of observation. A peptide is not a protein from the pathogen; a gene can encode multiple proteins, and a transcriptomic contrast is not a new independent peptide measurement.

## 1. Inventory

The peptide table is a sequence catalog, one row per unique identifier. Biopython computes length, molecular weight, estimated charge at pH 7, pI, mean hydropathy, aromaticity, cysteine fraction and a defined hydrophobic-residue fraction. These are sequence descriptors, not experimental structural measurements. A separate activity table records a positive, finite IC50 and a traceable assay identifier. Censored/inactive observations require a richer assay schema and must not be entered as invented exact IC50s. Every peptide is paired with every organism. Missing assay values remain missing.

## 2. Reference setup

A reference proteome FASTA contains stable protein identifiers. The optional crosswalk script reads GFF3 CDS attributes to connect proteins to genes. It fails on duplicate FASTA IDs, unresolved or ambiguous mappings. Annotation systems using transcript/Parent chains need a dedicated resolver before import. The input protein table permits several proteins per gene but one record per organism/protein ID. Maintain accession, strain, release and source metadata locally.

## 3. Localization and protease evidence

Prediction tools answer complementary questions. Signal-peptide tools suggest secretion; topology tools suggest membrane association; localization tools suggest compartment. No one result proves that a protein is exposed to an external peptide. The example rules require positive signal peptide, non-transmembrane topology and extracellular localization for the extracellular category, retain surface candidates separately, and mark periplasmic/internal candidates contextual. Unresolved data are unknown. These simplified rules are intentionally configurable by replacing the normalized evidence or implementation after domain review.

A protease is supported in the example when homology, domain and catalytic-status fields all support the call. Annotation-only or incomplete matches are retained as review. Inhibitors or inactive homologs must not be marked as catalytically supported. A family assignment is not an experimentally confirmed substrate preference.

## 4. RNA-seq

The optional DESeq2 template consumes integer counts and metadata. It checks sample IDs, integer counts, sample replication and model-matrix identifiability; filters low counts; estimates a negative-binomial model; and calculates a target-versus-baseline contrast. Batch is included if present with multiple levels. Filtered genes retain missing statistics. Expression outputs are joined by organism and gene identifier, then classified using the configured adjusted-p-value and absolute log-fold-change thresholds. Distinct contrasts remain distinct. The Python run imports these normalized statistics; it does not run alignment or DESeq2 automatically.

An induced transcript is not a measurement of protein abundance, secretion or catalytic activity. A time contrast must be interpreted against its actual experimental baseline and tissue. Host entry windows should be supplied as curated context rather than inferred from a time label alone.

## 5. Virulence and evidence integration

Phenotype observations are mapped to proteins with organism-specific identifiers. In the simplified example, reduced virulence and high mapping confidence indicate supported evidence. Real analyses require host, strain, assay and publication provenance. The static table is expanded into a protein-by-contrast table without pretending replicated contrast rows are distinct proteins. The organism summary uses unique protein counts and exposes unknown localization explicitly. Pathogen-wide counts provide context and do not by themselves distinguish peptides within an organism.

## 6. Optional pattern evidence

A normalized rule record identifies the organism, exact entry, pattern mode, allowed characters and source. The example counter demonstrates internal adjacent-character matches and terminal indicators using fictional rules only. The relevant entry must match a supported direct-contact protein before features are emitted. Expression and virulence overlap accompany each feature as context. An unknown rule is not replaced by a zero value. Real protease specificity transfer, folding, terminal modifications, substrate context and catalytic conditions require separate validation; the simple counter does not model them.

## 7. Calibration and reference profiles

The user supplies reference classes based on a comparable activity experiment. Each feature is scaled by the minimum and maximum in the measured reference subset. Constant or missing features are excluded across all peptides for that organism. Out-of-range observations are flagged, not clipped. A reference centroid is the mean scaled feature vector for the class. Within each configured domain, the RMS difference from each centroid gives a distance; domain distances are averaged. Feature domains are explicit to reduce uncontrolled duplication of correlated descriptors, but do not establish independence. Equal domain weights are an illustrative design choice, not fitted biological weights.

Descriptive Spearman rho is the Pearson correlation of feature ranks and measured IC50 ranks. The direction and magnitude show association within the measured set, not cause or predictive accuracy. The nearest class is a relative similarity label, not an absolute biological activity classification. Rank uses distance to the strong profile rounded to six decimal places for computational tie handling, not a biological precision threshold. The report displays measured assay results separately from computed features.

## 8. Reporting and provenance

CSV outputs keep static proteins, contrast-level evidence, assay inventory, pattern evidence, calibration diagnostics and candidate profiles separately accessible. The Markdown report explains the scope. Input hashes, output hashes, environment versions and UTC timestamps are captured for reproducibility. The run refuses to overwrite a nonempty output directory; this prevents accidental replacement but is not an immutable archival system.

## 9. Extending the workflow

To move from a demonstration to a research analysis, use authorized and consistently curated data, validate normalized import adapters, define evidence rules before evaluation, and assess uncertainty with independent holdouts. The current implementation is a portfolio example of data engineering and transparent scientific computation, not a production research system.
