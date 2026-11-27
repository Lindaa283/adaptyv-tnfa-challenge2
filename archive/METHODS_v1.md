# Methods – TNF-α binder candidates (Challenge 2, round 2)

Run: `python3 design.py && python3 score.py` (pure standard-library Python, seed 20261011).

## Approach
1. **Topology.** 70% three-helix bundles (3 × 17–22 aa helices), 30% helical hairpins (2 × 24–30 aa); 53–69 aa total. Helices are joined by short loops (GS, PG, GGSGG, SPG, GSG, DPS, GDG).
2. **Heptad layout.** Positions a/d are core (L/I/V/F/A), e/g are the designed "binding face" (Leu/Ile/Tyr/Phe/Arg/Gln/Asn/Ser/Thr…, aromatic/aliphatic enriched to mimic a hydrophobic-rich interface), b/c/f are solvent-exposed (E/K/R/D/Q/A). Helix N-caps are S/D/T.
3. **pH switch.** 3–7 His are placed on the binding face, most with an Asp/Glu at i+3/i+4 (His–acid pairs); ~40% of designs also carry one boundary-core His. The idea: at pH 7.4 His is neutral and packs/H-bonds; at pH 6.0 it is partially protonated, adding positive charge and perturbing the interface (and, for core His, fold stability).
4. **Filters.** No Cys/Met/Trp; no N-X-S/T sequons; no ≥6 hydrophobic runs or triple repeats; net charge between −6 and +1 (nominal); few hydrophobic solvent positions.
5. **Diversity.** Greedy selection of 20 from ~1600 passing candidates with pairwise SequenceMatcher ratio < 0.55 (relaxed stepwise if needed).
6. **Scoring (`score.py`).** Chou-Fasman helix propensity; Eisenberg hydrophobic moment (100°/residue) per helix and mean hydropathy of face residues; Henderson-Hasselbalch charge at pH 7.4/6.0 (His pKa 6.0, free-solution value) and their delta; His count/pairing; a crude instability proxy; aggregation-prone stretches (≥5 hydrophobic run or 7-mer mean Kyte-Doolittle >1.6); longest exact substring match against a few TNF-binder motifs. The weighted composite used for ranking is arbitrary and untuned.

## Limitations (please read)
- **No structure prediction or validation was run** (no GPU, no AlphaFold/ESM/Rosetta). Whether these sequences fold into helical bundles is unknown; helix propensity is only a sequence heuristic.
- **No docking or interface modelling.** The "binding face" is a generic hydrophobic/aromatic patch with no knowledge of the TNF trimer interface geometry, the adalimumab/infliximab epitope, or the specific human/mouse conserved residues. There is no reason to believe any design binds TNF-α, and mouse cross-reactivity was not assessed at all. Expected hit rate is low.
- The sequences are heuristic and effectively random within the grammar; the tooling is a filter and ranker, not a predictor of affinity.
- **pH-switch strength is a charge-based estimate only.** Ranking favours larger charge delta, but real His pKa values in a protein shift by ±1–2 units, and a His-rich surface may weaken pH 7.4 binding too. Charge delta ≈ 0.5 per His is expected, not measured.
- The "instability-like" index is a hand-made dipeptide penalty, not the Guruprasad DIWV index. Net-charge target is a guess.
- Known-binder motifs (adalimumab CDR-H3/L3 etc.) were typed from memory and should be verified; the check only rules out long exact matches (≤5 aa matched here), not remote similarity. De novo status rests on the generation procedure, not on a database search.
- Recommended before submission: fold with AF2/ESMFold (pLDDT), dock/co-fold with the TNF trimer (e.g. AF-Multimer/Boltz/RFdiffusion+ProteinMPNN), check human/mouse conservation of contacts, and pH-6 vs pH-7.4 interface energetics; a human should review `submission_round2.csv` before anything is sent. Nothing has been submitted.

## Files
`design.py`, `score.py`, `candidates.json` (unscored), `designs.json` (full metadata incl. per-residue regions, metrics, rank), `submission_round2.csv` (name, sequence, molecule_class, rank, topology, metrics; ranked best-first).
