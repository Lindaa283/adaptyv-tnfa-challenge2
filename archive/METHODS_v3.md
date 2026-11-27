# METHODS v3 — ideal-helix register filter (DeepSeek recommendation)

Scripts: `helix_register.py` (geometry/charge checks), `select_v3.py` (prune, regenerate, write outputs). Reuses `design_v2.py` (grammar, `build`), `score.py` (`score_design_v2`, `charge`) and `epitope.json`. Nothing was submitted.

## Checks (per design)
Ideal α-helix: 100°/residue, 1.5 Å rise, 2.3 Å radius; Cα coordinates are generated per helix.
1. **His on binding face.** Binding-face vector = circular mean (in the helix x–y plane) of the *other* intended-contact residues on the same helix (all contacts if the His were the only ones). Every `histidine_basic_switch` His must lie < 60° from it.
2. **No His–His within 4 positions** (|i−j| ≤ 4 forbidden).
3. **Net charge at pH 7.4 in [−2, +2]** (`score.charge`, simple pKa table).
4. **Flag charge at pH 6.0 > +4** (treated as a failing filter).

## Findings
- **All 20 v2 designs fail check 1** (min deviation 120°). The v2 grammar puts contacts on both `e` and `g` heptad positions; those flank the core ~200° apart, so their mean vector sits near the hydrophobic core and every His is ~80–170° off it. The v2 "switch on the binding face" claim was not geometrically supported.
- **Repair (new in v3):** keep only contacts on the same heptad side (e or g) as the helix's His; the dropped contact positions become non-contact solvent residues. Designs with His on both sides of one helix cannot be repaired (13/20 of the v2 pool). Because this halves contacts, the v2 minimums were relaxed to acid ≥ 1 and polar ≥ 2 contacts (other v2 constraints retained; v2's [−8,+5] charge window replaced by check 3).
- The repaired v2 pool gave only 1 survivor (<12), so extra candidates were regenerated with `design_v2.build` (seed `design_v2.SEED+3`, 40000 draws, same repair) until ≥12 diverse survivors existed. 19 of the final 20 are therefore regenerated designs, not v2 designs.

## Funnel (see `designs_v3.json["funnel"]`)
| stage | n | v2-base | His-face | His-His | q7.4 | q6.0 | all |
|---|---|---|---|---|---|---|---|
| v2 pool, unrepaired | 20 | 20 | 0 | 14 | 14 | 12 | 0 |
| v2 pool, repaired | 7 | 1 | 7 | 7 | 4 | 4 | 1 |
| regenerated + repaired | 20479 | 1461 | 20406 | 20479 | 1333 | 1511 | 47 |

48 survivors total → 20 selected greedily by v2 composite with pairwise sequence similarity < 0.68. Ranking = v2 composite (heuristic weights, unchanged). Outputs: `submission_round2_v3.csv` (metrics + `charge_pH6_0`, `max_his_face_deviation`, `his_his_pairs_4`), `submission_round2_v3_minimal.csv` (name,sequence,molecule_class; best first), `designs_v3.json`.

## Limitations (honest)
- **No folding, docking, MD or binding prediction of any kind.** Everything is sequence heuristics plus idealized geometry.
- Ideal rigid helices only: real helix bundles bend/supercoil, and face orientation depends on the unmodelled 3-helix packing and loops; the "binding face" is defined by the design's own *hypothesized* contacts, not by a structure of TNF-α.
- The 60° threshold is a judgement call; angles are quantized to 20° steps by the 100°/residue register.
- The His→Lys/Arg pH-switch mechanism, the Lys↔TNF-acidic contact assignment (DeepSeek's second condition), the mouse cross-reactivity and the pH selectivity are unvalidated hypotheses. Check 4 only flags overall charge; strong positive net charge at pH 6 may still affect binding either way.
- The repair removes contacts (fewer intended interactions per helix); this makes the geometry self-consistent but plausibly weakens affinity.
- Charge model is a crude Henderson–Hasselbalch sum ignoring local pKa shifts; the His pKa 6.0 is assumed.
- Selection among 48 survivors by an arbitrary composite; survivors were chosen by filter satisfaction, so the pool is partly selected for the metric.
