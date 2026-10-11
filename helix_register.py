#!/usr/bin/env python3
"""Ideal alpha-helix register check for the pH-switch His residues (v3).
Geometry only: 100 deg/residue, 1.5 A rise, 2.3 A radius. No folding, docking
or energetics are involved; helices are assumed ideal and rigid."""
import math
from score import charge

DEG, RISE, RADIUS = 100.0, 1.5, 2.3
MAX_DEV = 60.0          # degrees between His and binding-face vector
HIS_MIN_SEP = 5         # His-His forbidden within 4 positions
Q74 = (-2.0, 2.0)
Q60_MAX = 4.0

def coord(i):
    """Cartesian coordinate (A) of the C-alpha of residue i (0-based) in a helix."""
    t = math.radians(DEG * i)
    return (RADIUS * math.cos(t), RADIUS * math.sin(t), RISE * i)

def angle(i):
    x, y, _ = coord(i)
    return math.degrees(math.atan2(y, x))

def circ_mean(idx, ref0):
    """Mean direction of residues idx (helix-local indices) and resultant length."""
    x = sum(coord(i - ref0)[0] for i in idx)
    y = sum(coord(i - ref0)[1] for i in idx)
    return math.degrees(math.atan2(y, x)), math.hypot(x, y) / (RADIUS * len(idx))

def angdiff(a, b):
    return abs((a - b + 180) % 360 - 180)

def check_design(d):
    """Return dict of geometry/charge checks for one design (candidate or scored)."""
    s, helices = d['sequence'], d['helices']
    contacts = d['intended_contacts']
    switch_pos = {c['binder_position'] - 1 for c in contacts if c['mode'] == 'histidine_basic_switch'}
    his_all = [i for i, a in enumerate(s) if a == 'H']
    details = []
    for a, b in helices:
        sw = [i for i in switch_pos if a <= i < b]
        if not sw:
            continue
        # binding face = mean direction of the other (non-switch) contact residues
        # on this helix; fall back to all contacts if the His are the only ones.
        others = [c['binder_position'] - 1 for c in contacts
                  if a <= c['binder_position'] - 1 < b and c['binder_position'] - 1 not in switch_pos]
        ref = others or [c['binder_position'] - 1 for c in contacts if a <= c['binder_position'] - 1 < b]
        fa, coh = circ_mean(ref, a)
        for i in sorted(sw):
            dev = angdiff(angle(i - a), fa)
            details.append(dict(his_position=i + 1, helix=[a + 1, b], face_angle=round(fa, 1),
                                face_coherence=round(coh, 3), his_angle=round(angle(i - a), 1),
                                deviation_deg=round(dev, 1), on_face=dev < MAX_DEV))
    his_pairs = sum(1 for i in his_all for j in his_all if 0 < j - i < HIS_MIN_SEP)
    q74, q60 = charge(s, 7.4), charge(s, 6.0)
    return dict(
        his_register=details,
        max_his_face_deviation=max((x['deviation_deg'] for x in details), default=None),
        pass_his_face=bool(details) and all(x['on_face'] for x in details) and len(details) == len(switch_pos),
        pass_his_his=his_pairs == 0, his_his_pairs_4=his_pairs,
        pass_charge74=Q74[0] <= q74 <= Q74[1], charge_pH7_4=round(q74, 2),
        flag_charge60_high=q60 > Q60_MAX, charge_pH6_0=round(q60, 2))

def passes_all(r):
    return r['pass_his_face'] and r['pass_his_his'] and r['pass_charge74'] and not r['flag_charge60_high']

if __name__ == '__main__':
    import json, sys
    for d in json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'candidates_v2.json')):
        r = check_design(d)
        print(d['name'], passes_all(r), r['max_his_face_deviation'], r['charge_pH7_4'], r['charge_pH6_0'])
