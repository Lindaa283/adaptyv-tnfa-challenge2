

===== glm-4-plus =====
### (1) Format/Eligibility Compliance
- **✅ Compliant.** All 20 designs are single-chain (53-69aa), de novo (no known-binder motifs), and meet pH/charge constraints. CSV is correctly formatted with required columns. No Cys/Met/Trp or N-X-S/T sequons.

### (2) Scientific Weaknesses
- **Binding Unknown:** No structural validation or docking; "binding face" is generic, not tailored to TNF-α’s epitope. No cross-reactivity assessment.
- **pH-Switch Uncertainty:** Charge-based pH-switch ignores pKa shifts; His-rich designs may lose affinity at pH 7.4.
- **Stability Risk:** No folding checks; instability scores vary (e.g., tnfa_hisswitch_15: 7.35).
- **Motif Matching:** Weak similarity to known binders (max 5-aa match); may lack functional paratopes.

### (3) Quick CPU-Only Improvements (<12h)
- **Filter Stability:** Remove designs with instability >5 (e.g., tnfa_hisswitch_15, 19).
- **Optimize His Placement:** Prioritize designs with His-acid pairs (e.g., tnfa_hisswitch_13 has 5 pairs) to strengthen pH-switch.
- **Increase Motif Matches:** Shorten exact-match checks to 3-aa to catch partial TNF-binder motifs.
- **Net Charge Refine:** Tighten charge range to -2 to +1 at pH 7.4 (exclude tnfa_hisswitch_02: +1.03).

### (4) Verdict
- **Submit with Edits.** The designs are a reasonable heuristic start, but remove unstable/weak pH-switch candidates (ranks 15, 19, 20). The approach is transparent about limitations, and quick filters can improve quality. Not a high-confidence submission, but meets baseline rules.


===== deepseek-reasoner =====
**(1) Format/eligibility**
- Basics pass: 20 rows, lengths 53–69 aa (10–250), standard AAs, no Cys/Met/Trp as claimed, ranks 1–20 sorted by composite descending.
- Header includes required `name,sequence,molecule_class`, but extra columns follow. If the parser is strict, resubmit exactly `name,sequence,molecule_class` in best-first order. `molecule_class="protein"` is probably fine; verify the challenge’s allowed vocabulary.
- De novo status is not independently verifiable from the CSV; the methods only rule out long exact matches to a few known motifs. Cross-reactivity and pH-switch behavior are not encoded in the format.
- No obvious disqualifying length/sequence-format issue.

**(2) Scientific weaknesses vs the three objectives**
- **Bind human TNF-α trimer:** No structure, docking, or interface modeling. The “binding face” is a generic hydrophobic/aromatic patch, not the TNF epitope or trimer interface. Foldability is unknown. Expected to be non-binding and possibly aggregation-prone.
- **Cross-react with mouse TNF-α:** Not assessed at all. Human and mouse TNF-α differ at many surface positions. A random face will almost certainly not hit a conserved epitope.
- **Bind pH 7.4 but not pH 6.0:** His count/charge delta is a weak proxy. His pKa shifts in proteins; His–Asp/Glu pairs can stabilize protonated His rather than disrupt binding; surface protonation may not abolish binding. The switch may be absent, weak, or inverted relative to TNF electrostatics.
- Ranking is arbitrary/untuned. No experimental or structural validation. Overall expected hit rate is near zero.

**(3) Concrete improvements feasible in <12 h CPU-only**
- Reformat to exact required CSV columns; remove extras if strict.
- Run BLASTp/HMMER against PDB/UniProt to confirm de novo status and remove close homologs.
- Align human TNF-α (P01375) and mouse TNF-α (P06804); map conserved surface residues onto PDB 1TNF. Choose a conserved exposed patch and redesign the binding face toward that patch with H-bond/salt-bridge complementarity, not generic hydrophobics.
- If CPU structure tools are available: ESMFold/OmegaFold or Rosetta ab initio/fast relax on top candidates to filter by pLDDT/Rg. If time, Rosetta docking/interface ddG to the chosen conserved epitope; use PROPKA for His pKa.
- Redesign the pH switch: place 2–4 His at the binder–TNF interface where protonation causes steric/electrostatic clash or breaks a designed contact. Avoid His–acid pairs that may stabilize His+.
- Downselect to 20 diverse, low-aggregation, plausible-fold candidates. If no structure/docking can be run, do not submit as a serious entry.

**(4) Verdict**
Not worth submitting as a competitive entry. It is an honest heuristic-only draft, but there is no evidence for any of the three required objectives. Submit only if you need a participation/negative-control entry and accept likely failure; otherwise fix the CSV and do at least conserved-epitope targeting plus CPU folding/docking before submitting.
