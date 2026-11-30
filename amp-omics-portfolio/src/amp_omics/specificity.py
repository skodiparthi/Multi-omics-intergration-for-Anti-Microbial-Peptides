"""Illustrative pattern counting with explicitly supplied, curated rule records.

Rules are descriptive, not kinetic models. The demo contains fictional rules only.
No real protease substrate preferences are bundled.
"""
import numpy as np
import pandas as pd


def scan(sequence: str, mode: str, left: str, right: str) -> float:
    if mode == 'internal':
        return (sum(a in left and b in right for a,b in zip(sequence,sequence[1:])) /
                (len(sequence)-1)) if len(sequence) > 1 else np.nan
    if mode == 'n_terminal':
        return float(sequence[0] in right)
    if mode == 'c_terminal':
        return float(sequence[-1] in left)
    raise ValueError(f'Unknown mode: {mode}')


def interaction_table(catalog, rules, long):
    """Only produce features for documented, exposed, supported entry matches."""
    rows = []
    eligible = long[long.protease_supported & long.direct_contact]
    for rule in rules.itertuples(index=False):
        matches = eligible[(eligible.organism_id == rule.organism_id) &
                           (eligible.entry_id == rule.entry_id)]
        if matches.empty:
            continue
        induced = matches[matches.expression_status.eq('up')]
        for peptide in catalog.itertuples(index=False):
            rows.append({'organism_id':rule.organism_id,'peptide_id':peptide.peptide_id,
                         'entry_id':rule.entry_id, 'feature':f'pattern_{rule.entry_id}',
                         'value':scan(peptide.sequence.strip().upper(),rule.mode,str(rule.left),str(rule.right)),
                         'rule_source':rule.source,'matched_proteins':matches.protein_id.nunique(),
                         'upregulated_proteins':induced.protein_id.nunique(),
                         'accessible_virulence_overlap':matches.loc[matches.virulence_supported,'protein_id'].nunique(),
                         'interpretation':'sequence pattern only; not measured cleavage'})
    return pd.DataFrame(rows, columns=['organism_id','peptide_id','entry_id','feature','value','rule_source',
                                      'matched_proteins','upregulated_proteins','accessible_virulence_overlap','interpretation'])
