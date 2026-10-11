#!/usr/bin/env python3
"""Validate output integrity and design constraints, not biological activity."""
import csv
import json
from difflib import SequenceMatcher
from pathlib import Path
import score
from align_epitope import nw
root=Path(__file__).resolve().parent

def main():
    e=json.loads((root/'epitope.json').read_text())
    ds=json.loads((root/'designs_v2.json').read_text())
    pairs,_=nw(e['human_domain']['sequence'],e['mouse_domain']['sequence'])
    assert sum(a==b for _,_,a,b in pairs)==124 and len(pairs)==158
    assert len(ds)==20==len({d['sequence'] for d in ds})==len({d['name'] for d in ds})
    targets={t['human_mature']:t for t in e['epitope']['conserved_contacts']}
    for rank,d in enumerate(ds,1):
        s=d['sequence']; m=d['metrics']
        assert d['rank']==rank and m==score.score_design_v2(d,e)
        assert 10<=len(s)<=250 and set(s)<=set(score.PA) and len(s)==len(d['regions'])
        assert 2<=s.count('H')<=4 and m['his_acid_partnered']==m['n_his_core']==m['helix_internal_pg']==0
        assert m['basic_anchor_switch_count']==s.count('H') and m['switch_anchor_coverage']==2
        assert m['chemical_complementarity_fraction']==m['conserved_assignment_fraction']==1
        assert m['face_polar_charged_fraction']>=0.75 and m['agg_stretches']==0
        assert not m['has_sequon']
        for c in d['intended_contacts']:
            t=targets[c['human_mature']]
            assert c['mouse_mature']==t['mouse_mature']
            assert c['intended_protomer_role']==t['literature_protomer_role']
            assert d['regions'][c['binder_position']-1] in ['face','his']
        for i,a in enumerate(s):
            if a=='H': assert not any(s[j] in 'DE' for j in range(max(0,i-4),min(len(s),i+5)))
        assert all(s[i] in 'AVLIF' for i,r in enumerate(d['regions']) if r=='core')
    assert all(ds[i]['metrics']['composite']>=ds[i+1]['metrics']['composite'] for i in range(19))
    for name in ['submission_round2_v2.csv','submission_round2_v2_minimal.csv']:
        with (root/name).open() as f:
            reader=csv.DictReader(f); rows=list(reader)
            if 'minimal' in name: assert reader.fieldnames==['name','sequence','molecule_class']
        assert [(r['name'],r['sequence']) for r in rows]==[(d['name'],d['sequence']) for d in ds]
        assert all(r['molecule_class']=='protein' for r in rows)
    mx=max(SequenceMatcher(None,a['sequence'],b['sequence'],autojunk=False).ratio()
           for i,a in enumerate(ds) for b in ds[i+1:])
    assert mx<0.68
    print(f'PASS: 20 unique ranked candidates, lengths {min(len(d["sequence"]) for d in ds)}–{max(len(d["sequence"]) for d in ds)}; max pair similarity {mx:.4f}; all switch/epitope/CSV constraints pass.')

if __name__=='__main__': main()
