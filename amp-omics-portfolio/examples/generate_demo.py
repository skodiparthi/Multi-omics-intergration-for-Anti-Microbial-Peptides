"""Generate small fictional input tables. No real peptide sequences or biological results."""
import argparse
import csv
import json
from pathlib import Path


def generate(out: Path):
    out.mkdir(parents=True, exist_ok=True)
    def save(name, columns, rows):
        with (out/f'{name}.csv').open('w',newline='') as f:
            writer=csv.writer(f); writer.writerow(columns); writer.writerows(rows)
    # Artificial strings for software tests, not proposed bioactive peptides.
    seqs=['ACDFEGHC','ACEFHGDC','ADDEFGHI','DEEGHILM','ACDEFGIC','AADEHILM','CEFGHICD','DEFGHIKL']
    ids=[f'DEMO_{i+1:02}' for i in range(len(seqs))]
    orgs=['TOY_A','TOY_B']
    save('peptides',['peptide_id','sequence'],zip(ids,seqs))
    save('organisms',['organism_id','label','stage_context'],[(o,f'Fictional organism {o[-1]}','Illustrative time contrast; no biological interpretation.') for o in orgs])
    save('activity',['organism_id','peptide_id','ic50_um','assay_id','anchor_class'],
         [(o,ids[i],v,f'FICTIONAL_{o}',label) for o in orgs for i,(v,label) in enumerate(zip([1,2,5,9],['strong','strong','intermediate','weak']))])
    save('proteins',['organism_id','protein_id','gene_id'],[(o,f'P{i}',f'G{i}') for o in orgs for i in range(1,7)])
    save('localization',['organism_id','protein_id','signal_peptide','topology','localization'],
         [(o,f'P{i}','yes' if i<=2 else 'no','non_tm','extracellular' if i<=2 else 'internal') for o in orgs for i in range(1,6)])
    save('proteases',['organism_id','protein_id','entry_id','homology_support','domain_support','catalytic_status'],
         [(o,f'P{i}',f'TOY_RULE_{i}','yes','yes','supported') for o in orgs for i in [1,2,3]])
    save('expression',['organism_id','gene_id','contrast','log2fc','padj'],
         [(o,f'G{i}',c,2 if i<=2 else -1,0.01) for o in orgs for i in range(1,6) for c in ['later_vs_baseline','early_vs_baseline']])
    save('virulence',['organism_id','protein_id','phenotype','mapping_confidence'],[(o,'P2','reduced_virulence','high') for o in orgs])
    save('rules',['organism_id','entry_id','mode','left','right','source'],
         [('TOY_A','TOY_RULE_1','internal','DE','AG','FICTIONAL TEST RULE; not a real enzyme')])
    (out/'config.json').write_text(json.dumps({'dataset_label':'SYNTHETIC SOFTWARE DEMONSTRATION ONLY',
         'fdr':0.05,'lfc':1.0,'intrinsic_domains':{'composition':['cysteine_fraction','aromaticity'],
         'physicochemical':['charge_ph7','hydrophobic_fraction']},'pattern_features':{'TOY_A':['pattern_TOY_RULE_1']}},indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--out',type=Path,default=Path('example_data')); generate(p.parse_args().out)
