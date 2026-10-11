#!/usr/bin/env python3
"""Reproducible sequence mapping of a literature-defined epitope; no geometry."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
# Corrected contact numbering from Hu et al., JBC (2013), erratum (2014).
CONTACTS = [20,21,23,65,66,67,72,73,77,79,81,90,91,92,110,111,113,115,135,136,137,138,140,141,145,146]

def fasta(path):
    return ''.join(x.strip() for x in path.read_text().splitlines() if not x.startswith('>'))

def nw(a, b):
    """Global NW: match +2, mismatch -1, linear gap -2; diagonal/up/left ties."""
    f = [[0]*(len(b)+1) for _ in range(len(a)+1)]
    for i in range(len(a)+1): f[i][0] = -2*i
    for j in range(len(b)+1): f[0][j] = -2*j
    for i in range(1,len(a)+1):
        for j in range(1,len(b)+1):
            f[i][j] = max(f[i-1][j-1]+(2 if a[i-1]==b[j-1] else -1),f[i-1][j]-2,f[i][j-1]-2)
    i,j = len(a),len(b)
    rows = []
    while i or j:
        if i and j and f[i][j]==f[i-1][j-1]+(2 if a[i-1]==b[j-1] else -1):
            rows.append((i,j,a[i-1],b[j-1])); i-=1; j-=1
        elif i and f[i][j]==f[i-1][j]-2:
            rows.append((i,None,a[i-1],'-')); i-=1
        else:
            rows.append((None,j,'-',b[j-1])); j-=1
    return list(reversed(rows)),f[-1][-1]

def character(aa):
    if aa in 'KR': return 'basic'
    if aa in 'DE': return 'acidic'
    if aa in 'NQSTHYC': return 'polar'
    if aa in 'GPA': return 'small_or_conformational'
    return 'hydrophobic'

def main():
    human = fasta(ROOT/'human_tnfa.fasta')[76:233]
    mouse = fasta(ROOT/'mouse_tnfa.fasta')[78:235]
    assert len(human)==len(mouse)==157
    pairs,total = nw(human,mouse)
    mapping = [dict(human_mature=h,mouse_mature=m,human_precursor=h+76 if h else None,
                    mouse_precursor=m+78 if m else None,human_aa=x,mouse_aa=y,
                    conserved=x==y and x!='-',character=character(x) if x!='-' else None)
               for h,m,x,y in pairs]
    contacts = [r for r in mapping if r['human_mature'] in CONTACTS]
    for r in contacts:
        h=r['human_mature']
        r['literature_protomer_role'] = 'B' if h in [72,73,77,79,81,90,91,92,135,136,137] else 'A' if h in [20,21,23,65,66,67,110,111,113,115,141,145,146] else 'unspecified'
    conserved = [r for r in contacts if r['conserved']]
    counts = {c:sum(r['character']==c for r in conserved) for c in
              ['basic','acidic','polar','small_or_conformational','hydrophobic']}
    out = dict(human_domain=dict(accession='P01375',precursor_start=77,precursor_end=233,sequence=human),
               mouse_domain=dict(accession='P06804',precursor_start=79,precursor_end=235,sequence=mouse),
               alignment=dict(algorithm='Needleman-Wunsch',match=2,mismatch=-1,gap=-2,
                              tie_break='diagonal, human residue / mouse gap, mouse residue / human gap',
                              score=total,identities=sum(x==y for _,_,x,y in pairs),columns=len(pairs),
                              human=''.join(x for _,_,x,y in pairs),mouse=''.join(y for _,_,x,y in pairs),mapping=mapping),
               epitope=dict(definition='Corrected adalimumab contact footprint overlapping the receptor-binding site across adjacent TNF protomers; not the buried trimerization core or an identical infliximab footprint.',
                            sources=['https://pubmed.ncbi.nlm.nih.gov/23943614/',
                                     'https://pmc.ncbi.nlm.nih.gov/articles/PMC4118091/',
                                     'https://www.rcsb.org/structure/3WD5',
                                     'https://www.rcsb.org/structure/1TNF'],
                            all_contacts=contacts,conserved_contacts=conserved,
                            conserved_character_counts=counts,
                            nominal_conserved_sidechain_charge=counts['basic']-counts['acidic'],
                            switch_anchors=[r for r in conserved if r['character']=='basic'],
                            interpretation='Mixed polar/acidic patch with local conserved K65 and K90 basic anchors; whole-patch charge is not locally uniform.',
                            geometry_status='Literature footprint mapped by sequence only. No PDB coordinates, SASA, interprotomer distances, computed. A/B are relative literature protomer roles, not PDB chain IDs.'))
    (ROOT/'epitope.json').write_text(json.dumps(out,indent=2)+'\n')
    print(f"Alignment: {out['alignment']['identities']}/{len(pairs)}; conserved epitope: {len(conserved)}/{len(contacts)}; character: {counts}")

if __name__=='__main__': main()
