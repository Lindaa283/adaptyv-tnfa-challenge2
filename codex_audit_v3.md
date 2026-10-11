# Independent final audit — v3

Verdict: **PASS for the requested CSV hard rules and all four v3 filters, under the documented ideal-helix and charge models.** No submission performed; input artifacts were not changed. Passing these checks does not establish folding, binding, cross-reactivity, or pH selectivity.

## Scope and rule source

Audited both final CSVs, linked sequence/helix/contact annotations in `designs_v3.json`, and `METHODS_v3.md`. Official [Challenge 2 rules](https://proteinbase.com/competitions/anthropic-adaptyv-2026/challenges/tnf-alpha) were checked via current search-index excerpts (direct page fetch timed out). The ≤20 cap applies to Tracks 2/3; Track 1 has a different design-count requirement. The requested single-chain constraint is satisfied by all entries being uninterrupted protein sequences; the official format also permits Fabs. This audit covers the user's enumerated rules, not proof of scientific challenge performance or every possible eligibility condition.

## CSV checks

submission_round2_v3_minimal.csv: 20 rows; 20 unique names and sequences; 3 distinct headers; consistent row widths; all hard-rule format checks pass.

submission_round2_v3.csv: 20 rows; 20 unique names and sequences; 42 distinct headers; consistent row widths; all hard-rule format checks pass.

Both files have identical names, sequences, classes, and row order. Every sequence is a single uninterrupted uppercase chain containing only the 20 standard amino acids; lengths are 84–98 aa. All classes are `protein`. No duplicates occur within either file; overlap between the two representations is intentional.

Best-first ordering is consistent with the declared v2 heuristic composite: ranks 1–20, nonincreasing scores 6.470 to 5.595. Actual affinity-based best-first ranking cannot be verified without binding evidence.

Every CSV cell and header was inspected and checked for shape/content. Names are simple identifiers; sequences are amino-acid strings; the remaining cells are numeric values, booleans, `protein`, or `3H`. Headers are descriptive metric identifiers. No prose, imperative instructions, role delimiters, links, formula payloads, or prompt-injection-like text was found.

## Independent filter recomputation

Used fresh count-based Henderson–Hasselbalch code and independent trigonometry; did not import or invoke `score.charge`, `helix_register.check_design`, or cached filter flags. pKa values: N-terminus 8.0, C-terminus 3.6, K 10.5, R 12.5, H 6.0, D 3.9, E 4.3; C 8.3 and Y 10.1 included independently. No final sequence contains C; one contains Y, whose very small contribution is omitted by the existing charge function but does not alter any pass/fail or rounded CSV value.

Geometry uses CSV sequences matched exactly to JSON annotations, 100° per residue relative to each annotated helix start, and the circular mean of non-switch intended contacts on that helix. Every actual His is covered by a switch annotation and exactly one helix. No undefined mean direction was encountered. All-His fallback used for: none. The 2.3 Å radius cancels in these planar angles; the 1.5 Å rise does not enter the face test.

All 50 His residues pass strict deviation <60°; maximum deviation 50.000000°. No H–H pair has index separation ≤4 (minimum separation across designs: 7 residues). Unrounded pH 7.4 charges range -1.120092 to +1.919742, within [−2,+2]; pH 6.0 charges range +0.228589 to +3.709120, all ≤+4. Rounded charge/angle columns and pair counts match independent calculations. Maximum selected pairwise SequenceMatcher similarity is 0.540541, below 0.68.

| Design | Length | His | Max face deviation (°) | Min H–H index separation | Charge pH 7.4 | Charge pH 6.0 | Filters |
|---|---:|---:|---:|---:|---:|---:|---|
| tnfa_v3_01 | 86 | 3 | 30.000 | 14 | +0.915822 | +2.689433 | PASS |
| tnfa_v3_02 | 91 | 2 | 30.000 | 26 | +1.879099 | +3.228557 | PASS |
| tnfa_v3_03 | 97 | 3 | 20.000 | 14 | -0.081028 | +1.728620 | PASS |
| tnfa_v3_04 | 94 | 3 | 50.000 | 7 | +1.918171 | +3.709058 | PASS |
| tnfa_v3_05 | 90 | 3 | 30.000 | 7 | +0.917393 | +2.689496 | PASS |
| tnfa_v3_06 | 86 | 3 | 40.000 | 7 | +0.918179 | +2.689527 | PASS |
| tnfa_v3_07 | 89 | 2 | 30.000 | 42 | -1.117735 | +0.228683 | PASS |
| tnfa_v3_08 | 89 | 3 | 40.000 | 14 | -0.080242 | +1.709121 | PASS |
| tnfa_v3_09 | 96 | 2 | 13.657 | 41 | +1.878313 | +3.208995 | PASS |
| tnfa_v3_10 | 98 | 2 | 40.000 | 23 | -0.120100 | +1.209058 | PASS |
| tnfa_v3_11 | 92 | 2 | 40.000 | 39 | +0.877535 | +2.150372 | PASS |
| tnfa_v3_12 | 93 | 2 | 13.657 | 43 | +1.880193 | +3.236469 | PASS |
| tnfa_v3_13 | 91 | 2 | 40.000 | 35 | +0.876329 | +2.169855 | PASS |
| tnfa_v3_14 | 91 | 2 | 30.000 | 19 | +0.879892 | +2.248119 | PASS |
| tnfa_v3_15 | 86 | 3 | 50.000 | 7 | +1.919742 | +3.709120 | PASS |
| tnfa_v3_16 | 93 | 2 | 30.000 | 40 | +0.879415 | +2.177846 | PASS |
| tnfa_v3_17 | 93 | 4 | 40.000 | 7 | -0.045884 | +2.150372 | PASS |
| tnfa_v3_18 | 84 | 2 | 30.000 | 21 | +1.876741 | +3.169871 | PASS |
| tnfa_v3_19 | 94 | 2 | 40.000 | 48 | -1.120092 | +0.228589 | PASS |
| tnfa_v3_20 | 94 | 3 | 40.000 | 14 | +1.915028 | +3.650340 | PASS |

## METHODS_v3.md sanity check

The limitations are appropriately explicit: no folding/docking/MD or validated binding predictions; the face is defined by hypothesized contacts; pH selectivity and mouse cross-reactivity remain hypotheses. The rank is explicitly arbitrary heuristic scoring. No major claim of demonstrated biological success was found.

Minor corrections recommended:

- “Angles are quantized to 20° steps” is inaccurate for deviations from a circular-mean direction. Individual residue azimuths are multiples of 20° modulo 360°, but mean directions and deviations need not be (the final panel includes 10° and 30° maxima).
- “Keep only contacts on the same heptad side ... as the helix's His” applies only to helices containing switch His; the implementation leaves contacts on helices without a switch unchanged. “This halves contacts” is an approximate description, not an exact per-design guarantee.
- “No ... binding prediction of any kind” would be clearer as “no validated structure-based or experimental binding prediction”; the composite and contact assignments are heuristic proxies.
- The title should not imply full implementation of DeepSeek's recommendation: this tests His relative to the mean intended-contact face, not His relative to its particular Lys/Arg partner or that partner's specific conserved acidic TNF contact. The limitations already disclose that contact assignment is unvalidated.
- Funnel counts and historical v2-failure claims are recorded provenance; this final-sequence audit does not reproduce all 40,000 generation draws. They should not be read as independent evidence of binding quality.

No changes to METHODS or submission CSVs were made.

## Artifact fingerprints (SHA-256)

- `submission_round2_v3_minimal.csv`: `5d715bfa147ba7924b0367e452aa1358adac6aa47e7374c703e55fcc1f453486`
- `submission_round2_v3.csv`: `1c0abe0d200dfeb32ef14aa4d2ca579bce7d52dcf3f80d57eedb95d11a6318ad`
- `designs_v3.json`: `97591afea532b259edbbbb542b5cfffba94679808fa70f666ae9c2eb199aa5ed`
- `METHODS_v3.md`: `b9df9347f69ebe73ebd92888d8b96c3a1175f53e68c99de8131a1bf759f79d35`
