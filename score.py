#!/usr/bin/env python3
"""Sequence-level heuristic scoring + ranking. Reads candidates.json, writes
submission_round2.csv and designs.json. None of these metrics is a binding or
folding prediction; they are sanity filters only."""
import argparse
from pathlib import Path
import csv
import json
import math

# Chou-Fasman helix propensities
PA = dict(E=1.51, M=1.45, A=1.42, L=1.21, K=1.16, F=1.13, Q=1.11, W=1.08, I=1.08,
          V=1.06, D=1.01, H=1.00, R=0.98, T=0.83, S=0.77, C=0.70, Y=0.69, N=0.67,
          P=0.57, G=0.57)
# Eisenberg consensus hydrophobicity
EIS = dict(A=0.62, R=-2.53, N=-0.78, D=-0.90, C=0.29, Q=-0.85, E=-0.74, G=0.48,
           H=-0.40, I=1.38, L=1.06, K=-1.50, M=0.64, F=1.19, P=0.12, S=-0.18,
           T=-0.05, W=0.81, Y=0.26, V=1.08)
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2,
          I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9,
          Y=-1.3, V=4.2)
PKA = dict(Nterm=8.0, Cterm=3.6, D=3.9, E=4.3, H=6.0, C=8.3, Y=10.1, K=10.5, R=12.5)
# Known TNF-binder motifs recalled from memory (adalimumab CDR-H3/L3, WP9QY);
# illustrative only - verify against primary sources before relying on it.
KNOWN = ["VSYLSTASSLDY", "QRYNRAPYT", "YCWSQYLCY", "DYAMH", "AIT WNSGHIDYADSVEG".replace(" ", "")]
# Dipeptides flagged as destabilising/problematic in a crude instability proxy
BAD_DI = {"DG", "NG", "NS", "NT", "DP", "GG", "WW", "SS", "PP"}


def charge(seq, ph):
    q = 1 / (1 + 10 ** (ph - PKA["Nterm"])) - 1 / (1 + 10 ** (PKA["Cterm"] - ph))
    for a in seq:
        if a in "KR":
            q += 1 / (1 + 10 ** (ph - PKA[a]))
        elif a == "H":
            q += 1 / (1 + 10 ** (ph - PKA["H"]))
        elif a in "DE":
            q -= 1 / (1 + 10 ** (PKA[a] - ph))
    return q


def helix_propensity(seq, regions):
    idx = [i for i, r in enumerate(regions) if r != "loop"]
    return sum(PA[seq[i]] for i in idx) / len(idx)


def face_moment(seq, regions, helices):
    """Mean Eisenberg hydrophobic moment (100 deg/res) over each helix, plus the
    mean hydropathy of designed face residues (e/g/His)."""
    ms = []
    for a, b in helices:
        s = seq[a:b]
        x = sum(EIS[c] * math.cos(math.radians(100 * i)) for i, c in enumerate(s))
        y = sum(EIS[c] * math.sin(math.radians(100 * i)) for i, c in enumerate(s))
        ms.append(math.hypot(x, y) / len(s))
    face = [EIS[seq[i]] for i, r in enumerate(regions) if r in ("face", "his")]
    return sum(ms) / len(ms), sum(face) / len(face)


def his_info(seq, regions):
    pos = [i for i, c in enumerate(seq) if c == "H"]
    pairs = sum(1 for i in pos for j in pos if 0 < j - i <= 4)
    partner = 0
    for i in pos:
        if any(0 < abs(j - i) <= 4 and seq[j] in "DE" for j in range(len(seq))):
            partner += 1
    return dict(n_his=len(pos), n_his_face=sum(1 for r in regions if r == "his"),
                n_his_core=sum(1 for r in regions if r == "his_core"),
                his_his_pairs=pairs, his_acid_partnered=partner)


def instability_like(seq):
    di = [seq[i:i + 2] for i in range(len(seq) - 1)]
    return 100.0 * sum(d in BAD_DI for d in di) / len(di)


def agg_stretches(seq):
    n, i = 0, 0
    hyd = set("AVILMFWYC")
    run = 0
    for c in seq + "X":
        if c in hyd:
            run += 1
        else:
            n += run >= 5
            run = 0
    w = 7
    for i in range(len(seq) - w + 1):
        n += sum(KD[c] for c in seq[i:i + w]) / w > 1.6
    return n


def longest_common_substring(a, b):
    best = 0
    prev = [0] * (len(b) + 1)
    for i in range(1, len(a) + 1):
        cur = [0] * (len(b) + 1)
        for j in range(1, len(b) + 1):
            if a[i - 1] == b[j - 1]:
                cur[j] = prev[j - 1] + 1
                best = max(best, cur[j])
        prev = cur
    return best


def score_design(d):
    s, reg, hel = d["sequence"], d["regions"], d["helices"]
    m = {}
    m["length"] = len(s)
    m["helix_propensity"] = round(helix_propensity(s, reg), 3)
    m["face_hphob_moment"], m["face_mean_hydropathy"] = (round(v, 3) for v in face_moment(s, reg, hel))
    m["charge_pH7.4"] = round(charge(s, 7.4), 2)
    m["charge_pH6.0"] = round(charge(s, 6.0), 2)
    m["charge_delta"] = round(m["charge_pH6.0"] - m["charge_pH7.4"], 2)
    m.update(his_info(s, reg))
    m["instability_like"] = round(instability_like(s), 2)
    m["agg_stretches"] = agg_stretches(s)
    m["max_known_motif_match"] = max(longest_common_substring(s, k) for k in KNOWN)
    m["has_cys"] = "C" in s
    m["has_sequon"] = any(s[i] == "N" and s[i + 1] != "P" and s[i + 2] in "ST" for i in range(len(s) - 2))
    # composite (higher better); weights are arbitrary heuristics
    comp = 0.0
    comp += 3.0 * min(m["helix_propensity"] - 1.0, 0.25) / 0.25
    comp += 2.0 * min(m["face_hphob_moment"], 0.6) / 0.6
    comp += 2.5 * min(m["charge_delta"], 2.5) / 2.5
    comp += 1.5 if 4 <= m["n_his"] <= 6 else 0.5 if m["n_his"] in (3, 7) else 0
    comp += 1.0 * min(m["his_acid_partnered"], 3) / 3
    comp -= 0.3 * abs(m["charge_pH7.4"] + 3)          # mildly acidic/neutral target
    comp -= 0.1 * m["instability_like"] + 1.5 * m["agg_stretches"]
    comp -= 3.0 * (m["max_known_motif_match"] > 5)
    m["composite"] = round(comp, 3)
    return m



def score_design_v2(d, epitope):
    """Auditable grammar metrics; contact assignments are hypotheses, not predictions."""
    m = score_design(d)
    s = d['sequence']
    face = [i for i,r in enumerate(d['regions']) if r in ('face','his')]
    contacts = d['intended_contacts']
    lookup = {r['human_mature']:r for r in epitope['epitope']['conserved_contacts']}
    valid = []
    complementary = 0
    switches = 0
    for c in contacts:
        t = lookup.get(c['human_mature'])
        ok = bool(t and t['mouse_mature']==c['mouse_mature'] and t['human_aa']==c['target_aa'])
        valid.append(ok)
        aa = s[c['binder_position']-1]
        if ok:
            cls = t['character']
            complementary += ((cls=='acidic' and aa in 'KR') or
                              (cls=='basic' and aa in 'DEH') or
                              (cls=='polar' and aa in 'QNTS') or
                              (cls=='hydrophobic' and aa in 'YFA'))
            switches += aa=='H' and cls=='basic' and c['mode']=='histidine_basic_switch'
    m['intended_contact_count'] = len(contacts)
    m['conserved_assignment_fraction'] = round(sum(valid)/len(valid),3)
    m['chemical_complementarity_fraction'] = round(complementary/len(contacts),3)
    m['basic_anchor_switch_count'] = switches
    m['switch_anchor_coverage'] = len({c['human_mature'] for c in contacts if c['mode']=='histidine_basic_switch'})
    m['acid_target_contacts'] = sum(c['target_character']=='acidic' for c in contacts)
    m['polar_target_contacts'] = sum(c['target_character']=='polar' for c in contacts)
    m['face_polar_charged_fraction'] = round(sum(s[i] in 'DEKRHNQST' for i in face)/len(face),3)
    m['face_hydrophobic_fraction'] = round(sum(s[i] in 'AVILMFWYC' for i in face)/len(face),3)
    m['helix_internal_pg'] = sum(s[i] in 'PG' for a,b in d['helices'] for i in range(a+2,b-2))
    m['switch_his_fraction_pH7.4'] = round(1/(1+10**1.4),4)
    m['switch_his_fraction_pH6.0'] = 0.5
    m['switch_protonation_delta_proxy'] = round(switches*(0.5-1/(1+10**1.4)),3)
    # A pKa sweep shows sensitivity; no Coulomb energies or affinity are inferred.
    for pk in (5.0,6.0,7.0):
        m[f'switch_delta_pKa{pk:.1f}'] = round(switches*(1/(1+10**(6-pk))-1/(1+10**(7.4-pk))),3)
    # No reward for global charge delta, generic hydrophobic face, or His-acid pairs.
    m['composite'] = round(3*min(max(m['helix_propensity']-1,0),0.25)/0.25
                          + 2*m['face_polar_charged_fraction']
                          + min(m['acid_target_contacts'],3)/3
                          + min(m['polar_target_contacts'],4)/4
                          + min(m['switch_protonation_delta_proxy'],1.4)/1.4
                          - 0.12*abs(m['charge_pH7.4'])
                          - 0.1*m['instability_like'] - 2*m['agg_stretches']
                          - 4*m['his_acid_partnered'] - 4*m['n_his_core']
                          - 2*m['helix_internal_pg'],3)
    return m


def main_v2():
    root = Path(__file__).resolve().parent
    epitope = json.loads((root/'epitope.json').read_text())
    designs = json.loads((root/'candidates_v2.json').read_text())
    for d in designs:
        d['metrics'] = score_design_v2(d,epitope)
    designs.sort(key=lambda d:(-d['metrics']['composite'],d['sequence']))
    cols = list(designs[0]['metrics'])
    for rank,d in enumerate(designs,1): d['rank']=rank
    with (root/'submission_round2_v2.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['name','sequence','molecule_class','rank','topology']+cols)
        for d in designs:
            w.writerow([d['name'],d['sequence'],'protein',d['rank'],d['topology']]+[d['metrics'][c] for c in cols])
    with (root/'submission_round2_v2_minimal.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['name','sequence','molecule_class'])
        w.writerows([d['name'],d['sequence'],'protein'] for d in designs)
    (root/'designs_v2.json').write_text(json.dumps(designs,indent=2)+'\n')
    for d in designs:
        m=d['metrics']
        print(f"{d['rank']:2d} {d['name']} L={len(d['sequence'])} H={m['n_his']} acid-near-H={m['his_acid_partnered']} score={m['composite']}")


def main():
    designs = json.load(open("candidates.json"))
    for d in designs:
        d["metrics"] = score_design(d)
    designs.sort(key=lambda d: -d["metrics"]["composite"])
    for r, d in enumerate(designs, 1):
        d["rank"] = r
    cols = list(designs[0]["metrics"])
    with open("submission_round2.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "sequence", "molecule_class", "rank", "topology"] + cols)
        for d in designs:
            w.writerow([d["name"], d["sequence"], "protein", d["rank"], d["topology"]]
                       + [d["metrics"][c] for c in cols])
    with open("designs.json", "w") as f:
        json.dump(designs, f, indent=1)
    for d in designs:
        m = d["metrics"]
        print(f"{d['rank']:2d} {d['name']} L={m['length']} His={m['n_his']} "
              f"q7.4={m['charge_pH7.4']:+.1f} dq={m['charge_delta']:+.2f} comp={m['composite']}")


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--v2",action="store_true",help="score epitope-conditioned v2 candidates")
    args=parser.parse_args()
    main_v2() if args.v2 else main()
