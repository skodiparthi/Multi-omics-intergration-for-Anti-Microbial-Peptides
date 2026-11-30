# Input data contracts

All CSVs and `config.json` reside in the input directory. Headers are case sensitive; IDs must be nonmissing and unique at the declared grain. Blank numeric values represent unknowns. The synthetic generator writes complete illustrative examples.

| File | Unique key | Required other columns |
|---|---|---|
| peptides.csv | peptide_id | sequence |
| organisms.csv | organism_id | label, stage_context |
| activity.csv | organism_id, peptide_id | ic50_um, assay_id, anchor_class |
| proteins.csv | organism_id, protein_id | gene_id |
| localization.csv | organism_id, protein_id | signal_peptide, topology, localization |
| proteases.csv | organism_id, protein_id | entry_id, homology_support, domain_support, catalytic_status |
| expression.csv | organism_id, gene_id, contrast | log2fc, padj |
| virulence.csv | organism_id, protein_id | phenotype, mapping_confidence |
| rules.csv | organism_id, entry_id | mode, left, right, source |

Use `yes`/`no` for signal and support fields; `non_tm` or `tm` for topology; `extracellular`, `surface`, `periplasm`, `internal` or unknown/blank for localization. The simplified protease call requires `catalytic_status=supported`. Virulence support requires `phenotype=reduced_virulence` and `mapping_confidence=high`. The absence of a record is not evidence of absence. For rules, valid modes are `internal`, `n_terminal`, `c_terminal`; the `left` and `right` values are character sets (only the applicable set is used for a terminal mode). The source must be documented before use; fictional examples are not real cleavage evidence.

Activity is one harmonized observation per pair, expressed in micromolar units. Reference members need `anchor_class` equal to `strong`, `intermediate` or `weak` and a measured value. Leave `anchor_class` blank for all other observations. Replicate-level activity, conditions, uncertainty, dose response, strain matching and censored observations should be stored in separate source tables in a research extension; the demo does not aggregate incompatible assays.

`config.json` contains `dataset_label`, `fdr`, `lfc`, `intrinsic_domains` (mapping of domain names to descriptor names), and `pattern_features` (optional mapping of organism IDs to feature names in the form `pattern_<entry_id>`). Feature lists are fixed before comparison. A configured pattern must have qualifying protein evidence. Empty pattern lists leave an intrinsic-only analysis; missing mechanism is not scored as zero degradation.

## Output grain

| File | Grain |
|---|---|
| peptide_descriptors.csv | peptide |
| activity_audit.csv | organism × peptide |
| protein_evidence.csv | organism × protein |
| contrast_evidence.csv | organism × protein × contrast (or missing contrast) |
| organism_context.csv | organism |
| pattern_evidence.csv | organism × peptide × curated rule |
| calibration_diagnostics.csv | organism × selected feature |
| reference_recovery.csv | organism × reference peptide |
| relative_profiles.csv | organism × peptide |
| report.md | human-readable summary |
| run_metadata.json | input hashes, versions, execution duration, structural QC |
| output_manifest.json | hashes of generated files, excluding the manifest itself |
