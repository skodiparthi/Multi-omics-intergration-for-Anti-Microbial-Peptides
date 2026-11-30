"""End-to-end orchestration, auditable outputs and human-readable summaries."""
import argparse
from pathlib import Path
import json
import platform
import time
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import Bio
import scipy
from .io import read_table, manifest, write_json
from .inventory import descriptors, audit_activity
from .evidence import integrate, summarize
from .specificity import interaction_table
from .calibration import concordance, compare_profiles

SCHEMAS = {
 'peptides': (['peptide_id','sequence'], ['peptide_id']),
 'organisms': (['organism_id','label','stage_context'], ['organism_id']),
 'activity': (['organism_id','peptide_id','ic50_um','assay_id','anchor_class'], ['organism_id','peptide_id']),
 'proteins': (['organism_id','protein_id','gene_id'], ['organism_id','protein_id']),
 'localization': (['organism_id','protein_id','signal_peptide','topology','localization'], ['organism_id','protein_id']),
 'proteases': (['organism_id','protein_id','entry_id','homology_support','domain_support','catalytic_status'], ['organism_id','protein_id']),
 'expression': (['organism_id','gene_id','contrast','log2fc','padj'], ['organism_id','gene_id','contrast']),
 'virulence': (['organism_id','protein_id','phenotype','mapping_confidence'], ['organism_id','protein_id']),
 'rules': (['organism_id','entry_id','mode','left','right','source'], ['organism_id','entry_id']),
}


def run(input_dir: Path, output_dir: Path) -> None:
    start = time.perf_counter()
    started = datetime.now(timezone.utc).isoformat()
    if output_dir.exists() and any(output_dir.iterdir()):
        raise FileExistsError('Choose a new output directory; existing runs are not overwritten')
    inputs = {name: input_dir / f'{name}.csv' for name in SCHEMAS}
    config_path = input_dir / 'config.json'
    config = json.loads(config_path.read_text())
    if not config.get('dataset_label'):
        raise ValueError('dataset_label is required')
    tables = {n:read_table(p,*SCHEMAS[n]) for n,p in inputs.items()}
    if not 0 < float(config['fdr']) <= 1 or float(config['lfc']) < 0:
        raise ValueError('Invalid expression thresholds')
    expr = tables['expression']
    for c in ['log2fc','padj']:
        expr[c] = pd.to_numeric(expr[c],errors='raise')
    if not expr.padj.dropna().between(0,1).all():
        raise ValueError('Adjusted p-values must lie in [0,1]')
    features = descriptors(tables['peptides'])
    activity = audit_activity(tables['peptides'],tables['organisms'],tables['activity'])
    static, long = integrate(*(tables[n] for n in ['proteins','localization','proteases','expression','virulence']),
                             lfc=float(config['lfc']),fdr=float(config['fdr']))
    context = summarize(static,long)
    interactions = interaction_table(tables['peptides'],tables['rules'],long)
    ranks, diagnostics, recovery = [], [], []
    for org in tables['organisms'].organism_id:
        anchors = activity[(activity.organism_id == org) & activity.anchor_class.notna()]
        domains = {k:list(v) for k,v in config['intrinsic_domains'].items()}
        frame = features.copy()
        selected = config.get('pattern_features',{}).get(org,[])
        observed = interactions[interactions.organism_id == org]
        if not observed.empty:
            frame = frame.merge(observed.pivot(index='peptide_id',columns='feature',values='value').reset_index(),
                                on='peptide_id',how='left',validate='one_to_one')
        if selected:
            if not set(selected) <= set(frame.columns):
                raise ValueError(f'{org}: configured pattern features lack direct-contact evidence')
            domains['curated_patterns'] = selected
        diagnostics.append(concordance(frame,anchors,[c for cols in domains.values() for c in cols]).assign(organism_id=org))
        rank = compare_profiles(frame,anchors,domains).assign(organism_id=org)
        rank['mechanistic_scope'] = 'intrinsic + curated patterns' if selected else 'intrinsic only; pattern evidence unavailable or excluded'
        rank = rank.merge(activity[activity.organism_id==org][['peptide_id','evidence_status','ic50_um','anchor_class']],
                          on='peptide_id',validate='one_to_one')
        rank = rank.merge(context,on='organism_id',validate='many_to_one')
        ranks.append(rank)
        known = rank[rank.reference_member].copy()
        known['class_recovered'] = known.nearest_profile.eq(known.anchor_class)
        recovery.append(known[['organism_id','peptide_id','anchor_class','nearest_profile','class_recovered']])
    ranked = pd.concat(ranks,ignore_index=True)
    expected = len(tables['peptides'])*len(tables['organisms'])
    if len(ranked) != expected or ranked.duplicated(['organism_id','peptide_id']).any():
        raise RuntimeError('Pair completeness failure')
    output_dir.mkdir(parents=True,exist_ok=True)
    outputs = {'peptide_descriptors':features,'activity_audit':activity,'protein_evidence':static,
               'contrast_evidence':long,'organism_context':context,'pattern_evidence':interactions,
               'calibration_diagnostics':pd.concat(diagnostics),'reference_recovery':pd.concat(recovery),
               'relative_profiles':ranked}
    for name, table in outputs.items():
        table.to_csv(output_dir/f'{name}.csv',index=False)
    lines = ['# Evidence-aware peptide analysis', '', f"Dataset: {config['dataset_label']}", '',
             'Distances are relative reference similarity, not IC50, cleavage probability or validated efficacy.',
             'Reference recovery is in-sample; outcome labels define reference groups.', '']
    for row in tables['organisms'].itertuples(index=False):
        lines.extend([f'## {row.label}', '', str(row.stage_context), '',
                      '| Peptide | Relative rank | Nearest profile | Strong distance | Evidence |',
                      '|---|---:|---|---:|---|'])
        for r in ranked[ranked.organism_id==row.organism_id].itertuples(index=False):
            lines.append(f'| {r.peptide_id} | {r.relative_rank} | {r.nearest_profile} | {r.distance_strong:.4f} | {r.evidence_status} |')
        lines.extend(['', 'RNA induction is not enzyme activity; virulence evidence is context, not proof of peptide binding.', ''])
    (output_dir/'report.md').write_text('\n'.join(lines)+'\n')
    write_json(output_dir/'run_metadata.json',{'dataset_label':config['dataset_label'],'started_utc':started,
        'finished_utc':datetime.now(timezone.utc).isoformat(),'elapsed_seconds':time.perf_counter()-start,
        'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,
        'scipy':scipy.__version__,'biopython':Bio.__version__, 'pair_count':expected,
        'structural_qc':'PASS','reference_recovery_is_independent_validation':False,
        'exact_ic50_predicted':False,'inputs':manifest(list(inputs.values())+[config_path],input_dir)})
    write_json(output_dir/'output_manifest.json',{'files':manifest(list(output_dir.iterdir()),output_dir)})
    print(f'Completed {expected} pairs; outputs: {output_dir}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    run(args.input,args.output)

if __name__=='__main__':
    main()
