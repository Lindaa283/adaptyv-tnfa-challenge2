#!/usr/bin/env python3
"""Heuristic de novo minibinder generator (sequence level only, numpy-free).

Heptad layout per helix: a,d = core; e,g = designed binding face; b,c,f = solvent.
His residues are placed on the binding face (i/i+3/i+4 pairs with Asp/Glu) plus
optionally one boundary-core His, so protonation at pH 6.0 can disrupt binding.
Outputs candidates.json (20 diverse designs + per-residue region annotation).
"""
import json
import random
import re
from difflib import SequenceMatcher

SEED = 20261011
N_TRIES = 3000
N_KEEP = 20
HEPTAD = "abcdefg"

CORE_A = ["L", "I", "V", "L", "L"]
CORE_D = ["L", "L", "I", "F", "L", "A"]
SOLV = ["E", "E", "K", "K", "R", "D", "Q", "A", "E", "K", "S"]
FACE = ["L", "I", "Y", "F", "R", "N", "Q", "S", "T", "A", "K", "V", "Y"]
LOOPS = ["GS", "PG", "GGSGG", "SPG", "GSG", "DPS", "GDG"]
HYDROPHOBIC = set("AVILMFWYC")


def build_helix(length, phase, rng, n_his):
    """Return (seq list, region list) for one helix."""
    seq, reg = [], []
    for i in range(length):
        h = HEPTAD[(i + phase) % 7]
        if h == "a":
            seq.append(rng.choice(CORE_A)); reg.append("core")
        elif h == "d":
            seq.append(rng.choice(CORE_D)); reg.append("core")
        elif h in "eg":
            seq.append(rng.choice(FACE)); reg.append("face")
        else:
            seq.append(rng.choice(SOLV)); reg.append("solv")
    # helix capping / termini
    seq[0], reg[0] = rng.choice(["S", "D", "T"]), "cap"
    seq[1] = rng.choice(["E", "P", "D"]) if reg[1] != "core" else seq[1]
    seq[-1], reg[-1] = rng.choice(["K", "R", "E"]), "solv"
    # His pH switches on the face: His + nearby Asp/Glu partner (i+3/i+4)
    idx = [i for i in range(3, length - 3) if reg[i] == "face"]
    rng.shuffle(idx)
    placed = 0
    for i in idx:
        if placed >= n_his:
            break
        seq[i] = "H"; reg[i] = "his"
        placed += 1
        j = i + rng.choice([3, 4])
        if j < length - 1 and reg[j] in ("solv", "face") and rng.random() < 0.7:
            seq[j] = rng.choice(["D", "E"])
            if reg[j] == "face":
                reg[j] = "face"
    return seq, reg


def build_design(rng):
    topo = rng.choices(["3H", "2H"], weights=[0.7, 0.3])[0]
    nh = 3 if topo == "3H" else 2
    lo, hi = (17, 22) if topo == "3H" else (24, 30)
    total_his = rng.randint(3, 7)
    per = [0] * nh
    for _ in range(total_his):
        per[rng.randrange(nh)] += 1
    seq, reg, helices = [], [], []
    for k in range(nh):
        L = rng.randint(lo, hi)
        s, r = build_helix(L, rng.randrange(7), rng, per[k])
        start = len(seq)
        seq += s; reg += r
        helices.append([start, len(seq)])
        if k < nh - 1:
            loop = rng.choice(LOOPS)
            seq += list(loop); reg += ["loop"] * len(loop)
    # one boundary-core His in some designs (fold-level switch)
    if rng.random() < 0.4:
        cores = [i for i, r in enumerate(reg) if r == "core"
                 and any(a + 3 < i < b - 3 for a, b in helices)]
        if cores:
            i = rng.choice(cores); seq[i] = "H"; reg[i] = "his_core"
    return topo, "".join(seq), reg, helices


def passes(seq, reg):
    if len(seq) < 50 or len(seq) > 90:
        return False
    if re.search(r"N[^P][ST]", seq) or any(c in seq for c in "CMW"):
        return False
    if re.search(r"[AVILFYC]{6,}", seq) or re.search(r"(.)\1\1", seq):
        return False
    if re.search(r"D[GP]|NG|NS", seq.replace("PG", "..")):  # isomerisation / deamidation
        pass
    n = len(seq)
    net = sum(seq.count(x) for x in "KR") - sum(seq.count(x) for x in "DE")
    if not -6 <= net <= 1:
        return False
    hyd_surface = sum(1 for a, r in zip(seq, reg) if r in ("solv",) and a in HYDROPHOBIC)
    if hyd_surface > 0.15 * n:
        return False
    nhis = seq.count("H")
    return 3 <= nhis <= 8


def sim(a, b):
    return SequenceMatcher(None, a, b, autojunk=False).ratio()


def main():
    rng = random.Random(SEED)
    pool = []
    for _ in range(N_TRIES):
        topo, seq, reg, hel = build_design(rng)
        if passes(seq, reg):
            pool.append(dict(topology=topo, sequence=seq, regions=reg, helices=hel))
    print(f"{len(pool)} candidates passed filters")
    # greedy max-diversity pick, similarity cap relaxed if needed
    chosen = []
    for cap in (0.55, 0.62, 0.7, 0.8):
        for c in pool:
            if len(chosen) >= N_KEEP:
                break
            if c in chosen:
                continue
            if all(sim(c["sequence"], d["sequence"]) < cap for d in chosen):
                chosen.append(c)
    for i, c in enumerate(chosen, 1):
        c["name"] = f"tnfa_hisswitch_{i:02d}"
    with open("candidates.json", "w") as f:
        json.dump(chosen, f, indent=1)
    print(f"wrote {len(chosen)} designs to candidates.json")


if __name__ == "__main__":
    main()
