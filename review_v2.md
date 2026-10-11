

===== glm-4-plus =====
(1) Drop `tnfa_v2_17` (rank 17). Its composite score is significantly lower (6.204) than others in its tier, it has the highest crude dipeptide penalty (2.17), and its charge (pH 7.4: -0.12) is near the lower end of the acceptable range, potentially reducing affinity.

(2) The single highest-value improvement is to **re-run the design generation with a new random seed**. This is a CPU-only task that could yield a new pool of candidates with potentially better core properties (helix propensity, charge) and higher composite scores, as the current pool's top scores are clustered (6.8–6.6).

(3) **Submit**. The designs meet the formal requirements (length, class, cross-reactive epitope targeting, pH switch mechanism). While unvalidated, they represent a coherent, de novo approach with a logical, albeit unproven, binding strategy. The risk of not submitting is higher than the risk of submitting these in silico candidates.


===== deepseek-reasoner =====
**(1) Drop these 9**  
`v2_07, v2_11, v2_14, v2_15, v2_16, v2_17, v2_18, v2_19, v2_20`

Reasons:  
- `v2_07/11/14/19`: very high positive charge at pH 7.4 (`+3.9` to `+5.0`), rising to `+5.6` to `+7.2` at pH 6.0. That likely increases, not decreases, binding to acidic TNF at pH 6.  
- `v2_15/17/18`: only 2 His, weak switch coverage.  
- `v2_16/20`: His–His pair(s), plus low composite/rank.  
- `v2_20`: lowest composite, long, hydrophobic face worse than the rest.

Keep the top 11 if you prune.

**(2) Highest-value CPU-only improvement**  
Replace the sequence-distance His–Lys switch filter with an **ideal α-helix/coiled-coil register check**. For each design, compute ideal helix coordinates and require the intended switch His to be on the same face as the Lys/Arg it is supposed to repel, and that Lys/Arg must be assigned to a conserved TNF acidic contact. Also forbid His–His pairs and enforce net charge at pH 7.4 in `[-2, +2]`. This directly tests whether the pH switch is geometrically plausible, which is the main failure mode.

**(3) Submit or not?**  
**Submit.** If you can implement (2) in the remaining time, submit the top 10–12 pruned designs. If not, submit all 20 ranked as-is. Under a max-20 format, extra designs do not reduce the chance of the good ones. But be explicit in any writeup: no folding, docking, or binding was validated; mouse cross-reactivity and pH selectivity are hypotheses only.
