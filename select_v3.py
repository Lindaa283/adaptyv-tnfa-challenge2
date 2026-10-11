#!/usr/bin/env python3
"""v3: re-score and prune the v2 pool with ideal-helix register filters.
Stages: (0) raw v2 pool, (1) register repair (drop contacts on the heptad side
opposite the switch His), (2) filters. If < MIN_SURVIVORS, regenerate extra
candidates with design_v2.build and push them through the same pipeline."""
import copy, csv, json, random
from difflib import SequenceMatcher
from pathlib import Path
import design_v2 as D
import helix_register as H
from score import score_design_v2
ROOT = Path(__file__).resolve().parent
MIN_SURVIVORS, MAX_OUT, MAX_GEN = 12, 20, 40000
FILTERS = ['v2_constraints', 'pass_his_face', 'pass_his_his', 'pass_charge74', 'pass_charge60']

def side(local_index):  # heptad letter of the helix-local index (grammar: 'abcdefg'[i%7])
    return 'abcdefg'[local_index % 7]

def repair_register(d):
    """Keep only contact residues on the same heptad side (e or g) as the switch
    His of that helix, so the contacts form one coherent face. Returns None if a
    helix has its His on both sides (no single face is defined)."""
    d = copy.deepcopy(d)
    drop = set()
    for a, b in d['helices']:
        sw = [c['binder_position'] - 1 for c in d['intended_contacts']
              if a <= c['binder_position'] - 1 < b and c['mode'] == 'histidine_basic_switch']
        if not sw:
            continue
        sides = {side(i - a) for i in sw}
        if len(sides) != 1:
            return None
        keep = sides.pop()
        for c in d['intended_contacts']:
            i = c['binder_position'] - 1
            if a <= i < b and side(i - a) != keep:
                drop.add(i)
    s = list(d['sequence'])
    for i in drop:
        s[i] = 'A' if d['regions'][i] == 'face' else s[i]
        d['regions'][i] = 'solv'
    d['sequence'] = ''.join(s)
    d['intended_contacts'] = [c for c in d['intended_contacts'] if c['binder_position'] - 1 not in drop]
    d['design_version'] = 3
    return d

def v3_base(d):
    """design_v2.passes with contact-count minimums halved (acid>=1, polar>=2)
    because the register repair keeps only one heptad side per helix; the v2
    charge window is superseded by the stricter v3 [-2,+2] filter."""
    s, m = d['sequence'], d['metrics']
    return (10 <= len(s) <= 250 and 2 <= s.count('H') <= 4 and m['his_acid_partnered'] == 0
            and m['n_his_core'] == 0 and not D.re.search(r'(.)\1\1|N[^P][ST]', s)
            and not m['agg_stretches'] and m['face_polar_charged_fraction'] >= 0.75
            and m['acid_target_contacts'] >= 1 and m['polar_target_contacts'] >= 2)

def evaluate(d, epitope):
    d['metrics'] = score_design_v2(d, epitope)
    r = H.check_design(d)
    d['register'] = r
    flags = dict(v2_constraints=v3_base(d), pass_his_face=r['pass_his_face'], pass_his_his=r['pass_his_his'],
                 pass_charge74=r['pass_charge74'], pass_charge60=not r['flag_charge60_high'])
    d['filters'] = flags
    return flags

def funnel(label, ds, log):
    row = {f: sum(d['filters'][f] for d in ds) for f in FILTERS}
    row['all'] = sum(all(d['filters'].values()) for d in ds)
    row['total'] = len(ds)
    log[label] = row
    print(f"[{label}] n={len(ds)} " + ' '.join(f"{k}={v}" for k, v in row.items() if k != 'total') )

def main():
    epitope = json.loads((ROOT / 'epitope.json').read_text())
    log = {}
    raw = json.loads((ROOT / 'candidates_v2.json').read_text())
    for d in raw: evaluate(d, epitope)
    funnel('v2 pool as submitted (no repair)', raw, log)
    repaired, unrepairable = [], 0
    for d in raw:
        r = repair_register(d)
        if r is None: unrepairable += 1; continue
        r['name'] = d['name'] + 'r'; evaluate(r, epitope); repaired.append(r)
    print(f'  {unrepairable} v2 designs unrepairable (His on both heptad sides of one helix)')
    funnel('v2 pool after register repair', repaired, log)
    pool = list(repaired)
    rng, seed_off, extra_seen = random.Random(D.SEED + 3), 0, 0
    if sum(all(d['filters'].values()) for d in pool) < MIN_SURVIVORS:
        gen = []
        for _ in range(MAX_GEN):
            g = D.build(rng, epitope); extra_seen += 1
            g = repair_register(g)
            if g is None: continue
            g['name'] = f'gen{len(gen)}'; evaluate(g, epitope); gen.append(g)
        funnel('regenerated via design_v2.build + repair', gen, log)
        pool += gen
    surv = [d for d in pool if all(d['filters'].values())]
    surv.sort(key=lambda d: (-d['metrics']['composite'], d['sequence']))
    chosen = []
    for d in surv:
        if d['sequence'] in {x['sequence'] for x in chosen}: continue
        if all(SequenceMatcher(None, d['sequence'], x['sequence'], autojunk=False).ratio() < 0.68 for x in chosen):
            chosen.append(d)
            if len(chosen) == MAX_OUT: break
    log['survivors_all_filters'] = len(surv); log['selected_diverse'] = len(chosen)
    print(f'survivors of all filters: {len(surv)}; selected (diverse, <0.68 similarity): {len(chosen)}')
    if len(chosen) < MIN_SURVIVORS: raise RuntimeError('fewer than 12 diverse survivors')
    for i, d in enumerate(chosen, 1):
        d['name'] = f'tnfa_v3_{i:02d}'; d['rank'] = i; d['topology'] = '3H'; d['design_version'] = 3
    cols = list(chosen[0]['metrics'])
    rcols = ['charge_pH6_0', 'max_his_face_deviation', 'his_his_pairs_4']
    with (ROOT / 'submission_round2_v3.csv').open('w', newline='') as f:
        w = csv.writer(f); w.writerow(['name', 'sequence', 'molecule_class', 'rank', 'topology'] + cols + rcols)
        for d in chosen:
            w.writerow([d['name'], d['sequence'], 'protein', d['rank'], d['topology']]
                       + [d['metrics'][c] for c in cols] + [d['register'][c] for c in rcols])
    with (ROOT / 'submission_round2_v3_minimal.csv').open('w', newline='') as f:
        w = csv.writer(f); w.writerow(['name', 'sequence', 'molecule_class'])
        w.writerows([d['name'], d['sequence'], 'protein'] for d in chosen)
    (ROOT / 'designs_v3.json').write_text(json.dumps(dict(funnel=log, designs=chosen), indent=2) + '\n')
    for d in chosen:
        r = d['register']
        print(f"{d['rank']:2d} {d['name']} L={len(d['sequence'])} H={d['sequence'].count('H')} "
              f"maxdev={r['max_his_face_deviation']} q7.4={r['charge_pH7_4']:+.2f} q6.0={r['charge_pH6_0']:+.2f} "
              f"score={d['metrics']['composite']}")

if __name__ == '__main__': main()
