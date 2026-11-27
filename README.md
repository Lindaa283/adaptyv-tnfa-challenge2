# TNF-alpha conditional minibinder designs (Anthropic x Adaptyv Challenge 2)

De novo three-helix minibinder sequences designed for the TNF-alpha challenge on
Proteinbase (Anthropic x Adaptyv Protein Design Competition, Challenge 2, Oct 2026).

**Status: unvalidated sequence design.** No folding, docking, MD, or experimental
validation was run (CPU only, no AlphaFold / ESM / Rosetta). Ranking is a heuristic
composite, not a binding prediction. Read `METHODS.md` for the full
limitation list before using anything here.

The pH switch (binding at pH 7.4, release at pH 6.0) and mouse TNF-alpha
cross-reactivity are **design hypotheses only**: both follow from sequence/charge
heuristics and species alignment, and neither was tested computationally or
experimentally.

## Contents
- `submission_round2_v3.csv` - 20 designs, ranked best-first, with metric columns.
- `submission_round2_v3_minimal.csv` - same 20 designs, `name,sequence,molecule_class` only.
- `METHODS.md` - methods and limitations.
- `align_epitope.py`, `design_v2.py`, `score.py`, `helix_register.py`, `select_v3.py` - pipeline (Python standard library only).
- `validate_v2.py`, `final_check.py` - output integrity checks.
- `reviews/` - independent critique passes run over the package before submission.
- `archive/` - superseded method drafts, kept for provenance.

Intermediate files from earlier rounds (`candidates.json`, `designs*.json`,
`submission_round2.csv`, `submission_round2_v2*.csv`) are left in place because the
pipeline scripts read and write them; the files submitted are the two `_v3` CSVs above.

## Tooling
Written with the help of AI coding assistants (Claude Code and Codex). The design
rules, the epitope definition and every limitation stated here were reviewed and are
owned by the author; the reviews in `reviews/` were run as independent critique passes.

## Reproduce
```sh
python3 align_epitope.py
python3 design_v2.py
python3 score.py --v2
python3 select_v3.py
python3 final_check.py
```

## Approach in one paragraph
Human TNF-alpha (P01375 77-233) and mouse TNF-alpha (P06804 79-235) were aligned
with Needleman-Wunsch (124/158 identities). Intended contacts were restricted to
residues exactly conserved between the two species, using the published adalimumab
footprint (Hu et al. 2013 and its 2014 correction) as the epitope definition.
pH switching is attempted by placing 2-4 histidines only at intended interface
positions, each paired with a conserved Lys/Arg anchor: neutral His as an H-bond
acceptor at pH 7.4, protonated His repelling Lys at pH 6.0. Candidates were filtered
on an idealised-helix register check, charge windows at pH 7.4 and 6.0, aggregation
and sequon proxies, then selected for sequence diversity.
