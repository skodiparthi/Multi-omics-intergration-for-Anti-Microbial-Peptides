"""Transparent reference-profile comparison; no predictive probabilities or IC50 extrapolation."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def concordance(features: pd.DataFrame, anchors: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    joined = anchors.merge(features, on='peptide_id', validate='one_to_one')
    result = []
    for col in columns:
        valid = joined[[col,'ic50_um']].dropna()
        rho = (float(spearmanr(valid[col], valid.ic50_um).statistic)
               if len(valid) >= 3 and valid[col].nunique() > 1 and valid.ic50_um.nunique() > 1 else np.nan)
        result.append({'feature':col, 'n':len(valid), 'spearman_rho':rho,
                       'interpretation':'descriptive; not independent validation'})
    return pd.DataFrame(result)


def compare_profiles(features: pd.DataFrame, anchors: pd.DataFrame,
                     domains: dict[str,list[str]]) -> pd.DataFrame:
    """Equal-weight domain distances, calibrated on measured anchors only.

    Missing/constant features are excluded, not set to zero. The set of usable
    columns is held fixed within each organism. Out-of-range values remain visible.
    """
    cols = [c for values in domains.values() for c in values]
    if len(cols) != len(set(cols)):
        raise ValueError('A feature cannot occur in multiple domains')
    labels = ['strong','intermediate','weak']
    if set(anchors.anchor_class) != set(labels):
        raise ValueError('All three reference classes are required')
    if anchors.ic50_um.isna().any() or anchors.peptide_id.duplicated().any():
        raise ValueError('Anchors require distinct peptides with measured activity')
    train = anchors.merge(features, on='peptide_id', validate='one_to_one')
    if len(train) != len(anchors):
        raise ValueError('Missing anchor feature rows')
    x = features.set_index('peptide_id')[cols].astype(float)
    ref = train.set_index('peptide_id')[cols].astype(float)
    lo, hi = ref.min(), ref.max()
    usable = [c for c in cols if hi[c] > lo[c] and np.isfinite(x[c]).all() and np.isfinite(ref[c]).all()]
    if not usable:
        raise ValueError('No nonconstant, complete features available')
    x = (x[usable] - lo[usable])/(hi[usable]-lo[usable])
    ref = (ref[usable] - lo[usable])/(hi[usable]-lo[usable])
    ref['anchor_class'] = train.set_index('peptide_id').anchor_class
    centroids = ref.groupby('anchor_class').mean()
    out = pd.DataFrame(index=x.index)
    for label in labels:
        ds = []
        for domain, columns in domains.items():
            use = [c for c in columns if c in usable]
            if not use:
                continue
            distance = np.sqrt(((x[use] - centroids.loc[label,use])**2).mean(axis=1))
            out[f'{domain}_distance_{label}'] = distance
            ds.append(distance)
        out[f'distance_{label}'] = pd.concat(ds, axis=1).mean(axis=1)
    distance_cols = [f'distance_{label}' for label in labels]
    out['nearest_profile'] = out[distance_cols].idxmin(axis=1).str.replace('distance_', '', regex=False)
    sorted_distances = np.sort(out[distance_cols].to_numpy(), axis=1)
    out['class_margin'] = sorted_distances[:,1] - sorted_distances[:,0]
    out['outside_anchor_range'] = ((x < 0) | (x > 1)).any(axis=1)
    out['usable_features'] = ';'.join(usable)
    out['excluded_features'] = ';'.join(c for c in cols if c not in usable)
    out['reference_member'] = out.index.isin(anchors.peptide_id)
    # Tie-aware rank; a distance is not a probability or potency estimate.
    out['relative_rank'] = out.distance_strong.round(6).rank(method='min').astype(int)
    return out.reset_index().sort_values(['relative_rank','peptide_id'])
