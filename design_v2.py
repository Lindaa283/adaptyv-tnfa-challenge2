#!/usr/bin/env python3
"""Epitope-conditioned de novo sequence grammar, not a structural design model."""
import json
import random
import re
from difflib import SequenceMatcher
from pathlib import Path
from score import score_design_v2
ROOT=Path(__file__).resolve().parent
SEED=20261012

def build(rng,epitope):
    targets=epitope['epitope']['conserved_contacts']
    by_class={c:[t for t in targets if t['character']==c] for c in ['basic','acidic','polar','hydrophobic']}
    seq=[]; regions=[]; helices=[]; contacts=[]
    nh=rng.choice([2,3,4])
    per=[1,1]
    for _ in range(nh-2): per[rng.randrange(2)]+=1
    for k in range(3):
        length=rng.choice([24,27,28,31])
        start=len(seq)
        local=[]; reg=[]
        for i in range(length):
            h='abcdefg'[i%7]
            if h in 'ad': aa=rng.choice('LLIAVA'); r='core'
            elif k<2 and h in 'eg': aa='Q'; r='face'
            else: aa=rng.choice('EKAQRS'); r='solv'
            local.append(aa); reg.append(r)
        local[0]='S'; reg[0]='cap'
        local[-1]='Q'; reg[-1]='cap'
        face=[i for i in range(3,length-3) if reg[i]=='face']
        rng.shuffle(face)
        switches=face[:per[k]] if k<2 else []
        for i in switches: local[i]='H'; reg[i]='his'
        protected={j for i in switches for j in range(max(0,i-4),min(length,i+5))}
        for i in protected:
            if local[i] in 'DE': local[i]=rng.choice('QA KS'.replace(' ',''))
        local_targets={c:[t for t in by_class[c] if t['literature_protomer_role']==('A' if k==0 else 'B')] for c in by_class}
        # Two hypothetical contact-bearing helices for opposite sides of a seam.
        # A/B below are intended roles, not measured crystallographic chain IDs.
        for i in sorted(face):
            if i in switches:
                target=by_class['basic'][k]  # H1 -> K65, H2 -> K90
                mode='histidine_basic_switch'
            else:
                choices=[c for c in ['acidic','polar','polar','basic','hydrophobic'] if local_targets[c]]
                if i in protected: choices=[c for c in choices if c!='basic']
                c=rng.choice(choices)
                target=rng.choice(local_targets[c])
                local[i]=rng.choice({'acidic':'KR','polar':'QNTS','basic':'DE','hydrophobic':'YFA'}[c])
                mode={'acidic':'salt_bridge','polar':'polar_contact','basic':'salt_bridge','hydrophobic':'limited_packing'}[c]
            contacts.append(dict(binder_position=start+i+1,human_mature=target['human_mature'],
                                 mouse_mature=target['mouse_mature'],target_aa=target['human_aa'],
                                 target_character=target['character'],intended_protomer_role='A' if k==0 else 'B',
                                 mode=mode,status='hypothetical; no docking'))
        seq+=local; regions+=reg; helices.append([start,len(seq)])
        if k<2:
            loop=rng.choice(['GSG','GQSG','SGPG'])
            seq+=list(loop); regions+=['loop']*len(loop)
    return dict(sequence=''.join(seq),regions=regions,helices=helices,topology='3H',
                intended_contacts=contacts,seed=SEED,design_version=2)

def passes(d):
    s=d['sequence']; m=d['metrics']
    return (10<=len(s)<=250 and 2<=s.count('H')<=4 and m['his_acid_partnered']==0
            and m['n_his_core']==0 and not re.search(r'(.)\1\1|N[^P][ST]',s)
            and not m['agg_stretches'] and -8<=m['charge_pH7.4']<=5
            and m['face_polar_charged_fraction']>=0.75
            and m['acid_target_contacts']>=2 and m['polar_target_contacts']>=3)

def main():
    epitope=json.loads((ROOT/'epitope.json').read_text())
    rng=random.Random(SEED); pool=[]
    for _ in range(6000):
        d=build(rng,epitope); d['metrics']=score_design_v2(d,epitope)
        if passes(d): pool.append(d)
    pool.sort(key=lambda d:(-d['metrics']['composite'],d['sequence']))
    chosen=[]
    for d in pool:
        if all(SequenceMatcher(None,d['sequence'],x['sequence'],autojunk=False).ratio()<0.68 for x in chosen):
            chosen.append(d)
            if len(chosen)==20: break
    if len(chosen)!=20: raise RuntimeError(f'Only {len(chosen)} diverse candidates')
    for i,d in enumerate(chosen,1):
        d.pop('metrics'); d['name']=f'tnfa_v2_{i:02d}'
    (ROOT/'candidates_v2.json').write_text(json.dumps(chosen,indent=2)+'\n')
    print(f'{len(pool)} passed; wrote {len(chosen)} diverse candidates')

if __name__=='__main__': main()
