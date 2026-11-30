"""Peptide catalog validation, descriptor calculation and activity audit."""
import numpy as np
import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from .io import require_subset

STANDARD = set('ACDEFGHIKLMNPQRSTVWY')


def descriptors(catalog: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for row in catalog.itertuples(index=False):
        sequence = str(row.sequence).strip().upper()
        if not sequence or not set(sequence) <= STANDARD:
            raise ValueError(f'{row.peptide_id}: invalid amino acid sequence')
        analysis = ProteinAnalysis(sequence)
        rows.append(dict(peptide_id=row.peptide_id, length=len(sequence),
                         charge_ph7=analysis.charge_at_pH(7), gravy=analysis.gravy(),
                         aromaticity=analysis.aromaticity(), cysteine_fraction=sequence.count('C')/len(sequence),
                         hydrophobic_fraction=sum(sequence.count(a) for a in 'AVILMFWY')/len(sequence),
                         molecular_weight=analysis.molecular_weight(), pi=analysis.isoelectric_point()))
    return pd.DataFrame(rows)


def audit_activity(catalog: pd.DataFrame, organisms: pd.DataFrame, activity: pd.DataFrame) -> pd.DataFrame:
    require_subset(activity, catalog, ['peptide_id'], 'activity peptide')
    require_subset(activity, organisms, ['organism_id'], 'activity organism')
    measured = activity['ic50_um'].notna()
    values = pd.to_numeric(activity.loc[measured, 'ic50_um'], errors='raise')
    if not np.isfinite(values).all() or (values <= 0).any():
        raise ValueError('IC50 must be positive and finite; censored values must stay missing')
    if activity.loc[measured, 'assay_id'].isna().any():
        raise ValueError('Measured activity requires an assay identifier')
    pairs = organisms[['organism_id']].merge(catalog[['peptide_id']], how='cross')
    pairs = pairs.merge(activity, on=['organism_id','peptide_id'], how='left', validate='one_to_one')
    pairs['evidence_status'] = np.where(pairs.ic50_um.notna(), 'MEASURED', 'UNMEASURED')
    return pairs
