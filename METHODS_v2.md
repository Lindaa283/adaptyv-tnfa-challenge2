# TNF-alpha v2 preparation methods

This package contains 20 de novo sequence-grammar candidates for a proposed single-chain three-helix minibinder. It is an unvalidated preparation package. Nothing was submitted and no submission form was opened.

## Reproduction

Run from this directory, with Python 3 standard library only:

```sh
python3 align_epitope.py
python3 design_v2.py
python3 score.py --v2
python3 validate_v2.py
```

The original v1 artifacts are retained. `score.py` without `--v2` retains the original v1 scoring workflow. V2 seed is 20261012; 6000 attempts yield 180 passing candidates before selection of 20. JSON stores zero-based half-open helix intervals and one-based binder contact positions. CSVs use `molecule_class=protein`, following v1 and the user's minimum schema; challenge vocabulary was not independently checked.

## Target mapping

`align_epitope.py` reads the supplied full-length FASTAs, slices human P01375 77–233 and mouse P06804 79–235 inclusive, and performs Needleman–Wunsch alignment with +2 identity, −1 mismatch, −2 linear gap. Traceback ties prefer diagonal, then human residue/mouse gap, then mouse residue/human gap. Both domains are 157 aa; alignment has 124 identities over 158 columns (78.48%). Every alignment row retains mature and precursor numbering for both species.

The epitope uses the corrected adalimumab contact list from [Hu et al.](https://pubmed.ncbi.nlm.nih.gov/23943614/) and its [2014 correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC4118091/). It is a receptor-overlapping antibody footprint across two protomers, not a direct calculation of receptor contacts or the buried trimerization interface. The 26 listed contact residues include 19 exact human/mouse matches. Their chemistry comprises 2 basic, 4 acidic, 9 polar, 3 small/conformational, and 1 hydrophobic residues, with nominal side-chain charge −2. Tyr is classified polar with packing potential, His polar/titratable, and Gly/Pro/Ala small/conformational; these categories describe residues, not solvent exposure or electrostatic potential.

Relative literature roles A/B distinguish adjacent protomers; they are not crystallographic chain IDs. K65 belongs to role A and K90 to role B. K65 maps to mouse mature K66; K90 maps to mouse K90. Roles for nonconserved R138/D140 are left unspecified and those sites are excluded. Reference structures are [1TNF](https://www.rcsb.org/structure/1TNF) and [3WD5](https://www.rcsb.org/structure/3WD5). Shell curl failed DNS resolution in this session; web retrieval verified literature and structure descriptions. No coordinate files were analyzed. The epitope is a literature-to-sequence mapping.

## Generation

Three helices of 24/27/28/31 residues are joined by GSG, GQSG or SGPG loops. Heptad a/d positions use L/I/V/A core residues; helix caps and noninterface surfaces favor soluble helix-compatible residues. The first two helices use e/g positions for an intended contact face, assigned respectively to literature protomer roles A/B; the third is a support helix. Every annotated contact targets an exactly conserved residue on the corresponding role. Conserved acidic targets receive K/R, polar targets Q/N/T/S, basic targets D/E or switch His, and the single conserved hydrophobic target limited Y/F/A packing. Gly/Pro contact sites are not assigned side-chain interactions. No known binder scaffold or antibody sequence is used.

Each candidate has 2–4 His, exclusively at intended interface positions, with at least one assigned to each of K65 and K90. Neutral His is proposed to accept a hydrogen bond from Lys at pH 7.4; protonated His is proposed to repel Lys at pH 6.0. No actual hydrogen-bond distance, orientation, clash, or repulsion was computed. Multiple His can be assigned to one anchor; simultaneous physical contacts are unverified. No binder Asp/Glu is permitted within ±4 sequence positions of any His, and core His is prohibited. This excludes local sequence acid partners but cannot exclude spatial acid partners after folding.

Filters require no sequons, triple repeats, sequence aggregation flags, or internal helix Pro/Gly; predicted whole-chain charge at 7.4 in [−8,+5]; face polar/charged fraction ≥0.75; at least two acidic-target and three polar-target assignments. Candidates are selected best-first from the scored pool with pairwise SequenceMatcher ratio <0.68. This is sequence diversity, not fold diversity or homology verification.

## Scoring and validation

V2 retains v1 descriptive metrics, but replaces its composite. Higher score is better. The composite rewards capped helix propensity (0–3 points), polar/charged face fraction (0–2), capped acidic-target count (0–1), capped polar-target count (0–1), and capped switch protonation delta (0–1). Penalties are 0.12 × absolute pH-7.4 charge, 0.1 × crude dipeptide index, 2 × aggregation flags, 4 × His–acid-neighbor count, 4 × core-His count, and 2 × internal-helix Pro/Gly count. All weights are arbitrary. Global charge delta, generic hydrophobic face, remembered motif matches, and His–acid pairing do not contribute rewards. Chemical complementarity and conserved-assignment fractions audit the grammar; their perfect values are not independent predictive evidence.

Free-solution His pKa 6 gives protonation fractions 0.0383 at pH 7.4 and 0.5 at pH 6.0. The per-switch difference is approximately 0.462; pKa 5/6/7 sensitivity metrics are included. Whole-chain charge includes N/C termini and D/E/H/K/R, using the inherited free-solution model. No pKa solver or interface free-energy model was used. Neither these values nor the ranking estimate binding affinity, selectivity, or detectability.

`validate_v2.py` checks alignment counts, 20 unique names/sequences, length/alphabet, recomputed scores, annotations, conservation/protomer-role consistency, His count and placement, absence of local His–acid partners, core composition, diversity, descending ranking, CSV/JSON agreement, and the exact minimal CSV header. It validates output integrity, not biological function.

## Limitations and outputs

No folding, docking, cofolding, structural relaxation, SASA, electrostatic potential, geometry feasibility, or experimental assay was performed. Three-helix foldability, monomeric state, presentation of an exposed contiguous face, and spanning of adjacent protomers are unknown. Heptad e/g positions flank the proposed core and can become buried; the labels alone cannot establish binding-face geometry. Conserved identities do not guarantee conserved accessibility or mouse binding. Basic binder groups complement acidic TNF sites but may also stabilize protonated His through unmodeled TNF acidic neighbors, weakening the desired switch. No detectable binding at pH 6.0 cannot be established without an assay and detection threshold. No database-wide homology search was performed; de novo provenance rests on generation from a grammar, not verified global novelty. Expected success is unknown and likely low.

`epitope.json` contains alignment and target mapping; `candidates_v2.json` contains unranked candidate metadata; `designs_v2.json` contains ranked metadata and scores. `submission_round2_v2.csv` contains required columns plus rank/topology/metrics; `submission_round2_v2_minimal.csv` has exactly `name,sequence,molecule_class` in identical best-first order. `codex_review.md` critiques v1. Ranking expresses sequence-heuristic preference only.
