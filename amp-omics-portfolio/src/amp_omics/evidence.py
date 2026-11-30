"""Integrate normalized public-tool outputs without treating missing evidence as negative."""
import numpy as np
import pandas as pd
from .io import require_subset

KEY = ['organism_id', 'protein_id']


def integrate(proteins, localization, proteases, expression, virulence, lfc=1.0, fdr=0.05):
    for name, table in [('localization', localization), ('proteases', proteases), ('virulence', virulence)]:
        require_subset(table, proteins, KEY, name)
    require_subset(expression, proteins, ['organism_id','gene_id'], 'expression gene')
    static = proteins.merge(localization, on=KEY, how='left', validate='one_to_one')
    static = static.merge(proteases, on=KEY, how='left', validate='one_to_one')
    static = static.merge(virulence, on=KEY, how='left', validate='one_to_one')
    # These are generic demonstration rules, not a validated localization classifier.
    signal = static['signal_peptide'].eq('yes')
    compartment = static['localization']
    static['exposure'] = np.select([
        signal & static['topology'].eq('non_tm') & compartment.eq('extracellular'),
        compartment.eq('surface'), compartment.isin(['periplasm','internal'])],
        ['extracellular','surface','contextual'], default='unknown')
    static['protease_supported'] = (static['domain_support'].eq('yes') &
        static['homology_support'].eq('yes') & static['catalytic_status'].eq('supported'))
    static['protease_status'] = np.select([static.protease_supported,
        static['homology_support'].notna() | static['domain_support'].notna()],
        ['supported','review'], default='unknown')
    static['direct_contact'] = static.exposure.isin(['extracellular','surface'])
    static['virulence_supported'] = static['phenotype'].eq('reduced_virulence') & static['mapping_confidence'].eq('high')
    # Expression is gene x contrast; one gene may encode several protein isoforms.
    long = static.merge(expression, on=['organism_id','gene_id'], how='left', validate='many_to_many')
    observed = long['padj'].notna() & long['log2fc'].notna()
    significant = observed & long['padj'].le(fdr)
    long['expression_status'] = np.select([significant & long.log2fc.ge(lfc),
        significant & long.log2fc.le(-lfc), observed], ['up','down','not_called'], default='unknown')
    return static, long


def summarize(static, long):
    rows = []
    for organism, group in static.groupby('organism_id'):
        exposed = group.protease_supported & group.direct_contact
        induced = long[(long.organism_id == organism) & long.protease_supported & long.direct_contact & long.expression_status.eq('up')]
        rows.append({'organism_id': organism, 'reference_proteins':len(group),
                     'unknown_exposure':int(group.exposure.eq('unknown').sum()),
                     'supported_proteases':int(group.protease_supported.sum()),
                     'direct_contact_proteases':int(exposed.sum()),
                     'virulence_supported':int(group.virulence_supported.sum()),
                     'accessible_virulence':int((group.virulence_supported & group.direct_contact).sum()),
                     'direct_contact_up_any':induced.protein_id.nunique()})
    return pd.DataFrame(rows)
