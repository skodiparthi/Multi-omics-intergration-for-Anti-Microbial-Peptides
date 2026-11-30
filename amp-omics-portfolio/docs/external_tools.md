# External tool integration

The following are common upstream components, not bundled implementations. Tool releases and data access must be selected, documented and licensed separately. The portfolio pipeline starts from normalized evidence CSVs; each external tool may require an adapter specific to its installed output format.

| Step | Possible tool | Normalize to |
|---|---|---|
| Reference retrieval | NCBI Datasets | FASTA, GFF3, protein/gene crosswalk |
| Signal peptide prediction | DeepSig / SignalP | signal_peptide |
| Membrane topology | TMbed | topology |
| Subcellular localization | DeepLoc or PSORTb | localization |
| Homology | BLAST+ against authorized curated MEROPS data | entry_id, homology_support |
| Domain annotation | InterProScan | domain_support, catalytic_status (curated) |
| Read QC / trimming | FastQC / fastp | archived read QC and trimmed reads |
| Alignment / quantification | suitable splice-aware or bacterial aligner; featureCounts | integer count matrix |
| Differential expression | DESeq2 | log2fc, padj, contrast, gene_id |
| Virulence | PHI-base or curated publications | phenotype, mapping_confidence |

For example, record a tool version command without depending on its output format:

```bash
python workflow/run_tool.py --log-dir outputs/tool-version -- python --version
```

Use a new log directory each time. Arguments are recorded, so never pass credentials or private tokens on the command line. For reference annotation systems with explicit `protein_id` and `gene_id` or `locus_tag` attributes:

```bash
python workflow/reference_crosswalk.py --fasta local_data/proteins.faa \
  --gff local_data/annotation.gff3 --organism EXAMPLE --out local_data/proteins.csv
```

The optional `workflow/deseq2.R` template accepts a CSV with gene IDs in the first column and sample IDs in the remaining columns. Sample metadata has `sample_id` first, `condition`, and optional `batch`. Run one target-vs-baseline contrast at a time:

```bash
Rscript workflow/deseq2.R local_data/counts.csv local_data/samples.csv \
  baseline later local_data/de_later.csv
```

Attach the organism identifier and combine contrasts into `expression.csv` using the data contract. The R script records `sessionInfo()` adjacent to its output. For a real multi-organism or host-dominated experiment, alignment strategy, mapping quality, read assignment, sample balance, replication and sensitivity to sample exclusion need separate review. The R template was not executed in the Python test environment. No raw sequencing files, genome references, proprietary databases or tool binaries are distributed.
