# Independent check of v2 package (Claude)

Nothing was submitted. All checks were run directly on `submission_round2_v2_minimal.csv` with a fresh script, not through `validate_v2.py`. I also ran `validate_v2.py` afterwards; it passes.

## 1. Hard-rule compliance: PASS (with one caveat)
- Header is exactly `name,sequence,molecule_class`. There are 20 data rows.
- 20 unique sequences and 20 unique names. There are no duplicates.
- Lengths run 85–97 aa, inside 10–250.
- Every sequence matches `^[ACDEFGHIKLMNPQRSTVWY]+$`. There are no X, B, Z, U, gaps, whitespace or lowercase characters.
- All `molecule_class` values are `protein`. That is what prompt.txt specifies. The real challenge vocabulary was not checked (METHODS_v2.md says the same). Confirm it against the official form before submitting.
- Rows are ordered rank 1 to 20. Ranking is by a heuristic composite, so the order carries no biological information.
- Maximum pairwise SequenceMatcher similarity is 0.53.

## 2. His placement rule (no D/E within 4 positions of any His): HOLDS
I checked every His against residues i−4 to i+4, clipped at the termini. There were **0 violations** across 65 His in the 20 sequences, with 2–4 His per design. `validate_v2.py` enforces the same window, so the two agree.

Observations:
- The rule is purely linear (sequence-local). Acid residues in other helices can still sit next to a His in 3D. The rule also says nothing about the target's acidic residues. That is intended in design (His opposite basic anchors), but the target side has not been modeled.
- Several designs have His–His spacing within 3 positions (01, 04, 07, 12, 16, 20). This is not a rule violation.

## 3. Remaining red flags
1. **Foldability is doubtful.** The sequences are very low-complexity:
   - Ala 313, Gln 305 and Ser 230 are the three most common residues across the set.
   - Large hydrophobics (L, I, V, F, M, W) make up only about 12–20% of each sequence.
   - There is only 1 W or M anywhere in the set, no Cys, and 3 Phe.
   - Individual designs are 9–24% Gln.
   - That is thin for a 85–97 aa three-helix bundle. The helices may be marginally stable or unfolded. A weakly folded protein would show no specific binding at either pH.
2. **The pH switch is a hypothesis only.** Histidine pKa is about 6.0–6.5, so the pH 7.4 to pH 6.0 change gives only partial protonation. Charge repulsion against nearby Lys/Arg on the target is the assumed mechanism. Nothing in the package models it, and the direction of the effect has not been tested. Net charge of the binders ranges from 0 to +5, so some designs may also bind nonspecifically through electrostatics.
3. **Epitope design is untested.** The adalimumab footprint spans two protomers, but no docking or structure prediction was run. With no GPU, no AlphaFold and no ESM, there is no evidence of binding to human TNF-alpha, binding to mouse TNF-alpha, or receptor-site engagement. Cross-reactivity rests on the 78.5% identity alignment alone.
4. **Size is above the prompt's suggestion.** The prompt asked for about 55–75 aa and these are 85–97. This is allowed (limit 250). The linkers (GSGS/GQSGS/GPGS) and the all-helix repeats may be what cause it.
5. **Homology and novelty were not checked** against known TNF binders beyond the package's own heuristics. The designs look sequence-novel, but that was not verified against a database.
6. **Terminal and linker patterns are repetitive.** Every sequence starts with `S` and 19 of 20 end `…Q`. Linkers between helices repeat the same few motifs (`GSGS`, `GQSGS`, `SGPGS`). That is cosmetic but suggests a template-driven set with low real diversity.
7. **Self-validation is circular.** `validate_v2.py` and `score.py` check the generator's own constraints. They pass by construction and are not evidence of function.

## Verdict
Format and hard-rule compliance are clean. The His/acid spacing constraint is satisfied in the final sequences. Biological plausibility is unvalidated and the main risk is that these sequences do not fold or bind. If a structure predictor or other validation becomes available, run it before committing the 20 slots.
