"""Build a simple protein/gene map from a GFF3 using explicit protein_id and gene attributes.
Complex Parent chains must be resolved upstream rather than guessed.
"""
import argparse
import csv
from urllib.parse import unquote
from pathlib import Path
from Bio import SeqIO


def build(fasta, gff, organism, output):
    ids=[r.id for r in SeqIO.parse(fasta,'fasta')]
    if len(ids)!=len(set(ids)): raise ValueError('Duplicate FASTA identifiers')
    mapping={}
    with open(gff) as f:
        for line in f:
            if line.startswith('#'): continue
            fields=line.rstrip('\n').split('\t')
            if len(fields)!=9 or fields[2]!='CDS': continue
            attrs={k:unquote(v) for part in fields[8].split(';') if '=' in part for k,v in [part.split('=',1)]}
            protein=attrs.get('protein_id'); gene=attrs.get('gene_id') or attrs.get('locus_tag')
            if protein and gene:
                if protein in mapping and mapping[protein]!=gene: raise ValueError(f'Ambiguous mapping: {protein}')
                mapping[protein]=gene
    missing=set(ids)-set(mapping)
    if missing: raise ValueError(f'{len(missing)} proteins lack an explicit mapping; resolve annotation before continuing')
    with open(output,'w',newline='') as f:
        w=csv.writer(f); w.writerow(['organism_id','protein_id','gene_id']); w.writerows((organism,p,mapping[p]) for p in ids)

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--fasta',required=True); p.add_argument('--gff',required=True); p.add_argument('--organism',required=True); p.add_argument('--out',required=True); a=p.parse_args(); build(a.fasta,a.gff,a.organism,a.out)
