# Submission package — Journal of Non-Crystalline Solids
Mg–Zn–Ca–Sr metallic glass MD study. Final numbering, 2026-12-05 (cross-potential rewrite + review response).

Figures and tables are numbered in order of first citation in the text, as
the journal requires. **This supersedes every earlier numbering.**

## Compositions

The archive run IDs (`x0` … `x6`) are **not** ordered by Sr content. The
manuscript uses labels that are, and Table 1 carries both:

| Manuscript label | measured Sr (at.%) | archive ID |
|---|---|---|
| Sr0    | 0.000 | x0 |
| Sr0.36 | 0.363 | x4 |
| Sr0.67 | 0.673 | x1 |
| Sr1.01 | 1.010 | x5 |
| Sr1.35 | 1.347 | x2 |
| Sr1.71 | 1.707 | x6 |
| Sr2.07 | 2.066 | x3 |

Every file in `tables/` and every dump in `ovito/` uses the archive IDs.

## Figures (citation order)

| | file | content | width | artwork | cited |
|---|---|---|---|---|---|
| Fig. 1  | Fig1_schematic           | simulation workflow                | 190 mm | line, 1000 dpi | 2 |
| Fig. 2  | Fig2_rdf_csro            | partial RDFs, Warren–Cowley CSRO, Sr–Sr null test | 190 mm | line, 1000 dpi | 3.1 |
| Fig. 3  | Fig3_structure           | Voronoi short-range order          | 140 mm | line, 1000 dpi | 3.1 |
| Fig. 4  | Fig4_glass_transition    | Tg on cooling and the dilation     | 190 mm | line, 1000 dpi | 3.2 |
| Fig. 5  | Fig5_heating             | heating run, no crystallisation    | 140 mm | line, 1000 dpi | 3.2 |
| Fig. 6  | Fig6_stress_strain       | stress–strain curves               | 140 mm | line, 1000 dpi | 3.3 |
| Fig. 7  | Fig7_Sr_effect           | strength and modulus vs Sr         | 190 mm | line, 1000 dpi | 3.3 |
| Fig. 8  | Fig8_strain_maps         | local strain fields                | 140 mm | combination, 500 dpi | 3.3 |
| Fig. 9  | Fig9_localization        | strain contrast and strength       | 190 mm | line, 1000 dpi | 3.3 |
| Fig. 10 | Fig10_neighbour_effects  | neighbour-resolved analysis        | 190 mm | line, 1000 dpi | 3.4 |
| Fig. 11 | Fig11_cross_potential    | Sun vs Jang potential, Sr0 glass   | 190 mm | line, 1000 dpi | 3.5 |
| Fig. 12 | Fig12_strain_rate        | strain-rate dependence             | 140 mm | line, 1000 dpi | 3.6 |

Each exists as `.pdf` (vector, submit this) and `.png` (for the Word file).

Renumbered from the 2026-11-30 set: the cross-potential figure enters as
Fig. 11, and the strain-rate figure moves from Fig. 11 to Fig. 12.
Fig. 3 was regenerated with the corrected full-icosahedron definition (below).

Supplementary: `FigS1_atomistic` — atomistic renders of the Sr2.07 glass,
not cited in the main text.

## Tables (citation order, all inline in the manuscript)

| | content | cited |
|---|---|---|
| Table 1 | measured compositions and archive IDs | 2.2 |
| Table 2 | properties by cooling rate | 3.3 |
| Table 3 | Sr slopes for strength and modulus | 3.3 |
| Table 4 | neighbour-resolved coefficients | 3.4 |
| Table 5 | Sr0 glass under the Sun and Jang potentials (`tables/Table5_cross_potential.csv`) | 3.5 |
| Table 6 | benchmark pair vs Sun et al. and experiment | 3.6 |

## Artwork specification

Widths 140 mm (1.5 column) or 190 mm (double), exact, no bbox cropping.
1000 dpi line art, 500 dpi combination. RGB. 7 pt Liberation Sans
(Arial-metric). Data lines 0.5 pt, axes 0.4 pt. Fonts embedded in the PDFs.

## Data notes

- Tg is available for 55 of 63 quenches. Eight quench logs were truncated
  when jobs were restarted and the volume–temperature record below ~460 K
  was lost: `x0_R3_s1/s2/s3`, `x1_R3_s1/s2/s3`, `x3_R2_s2`, `x3_R3_s3`.
  The structures themselves are complete (all `.data` files are at the full
  11,100,000 steps); only the thermo stream is missing. `tables/tg_refit.csv`
  records, per run, which log was used and how much of the fit window it covered.
- Mean atomic volume at 300 K is complete at 21/21 for the 0.1 K/ps series and
  is reported in `tables/r3_specific_volume.csv` (box bounds in `r3_box.txt`).
- Free volume is reported as a **negative** result: the correlation with peak
  stress under standard Voronoi tessellation disappears under the radical
  (Laguerre) construction. See `tables/radical_vs_standard.csv`.
- Chemical short-range order is reported two ways, because the global 3.99 Å
  cutoff taken from the first minimum of the total g(r) lies **inside** the
  Sr–Sr contact distance (4.30 Å from Goldschmidt radii; first Sr–Sr peak at
  4.51 Å). Warren–Cowley α is therefore quoted only for pairs whose first
  shell that cutoff contains (`tables/csro_v2.csv` also gives α at each pair's
  own first minimum and under a label-scramble control). The Sr–Sr result is
  instead a neighbour count within 5.6 Å against two label-permutation nulls
  that hold the atomic positions fixed (`tables/csro_null.csv`): size-binned
  permutation and a Ca/Sr-only exchange. Sr–Sr is depleted by 0.43 ± 0.09 and
  0.50 ± 0.12 respectively, while Ca–Ca is *enriched* by 1.33 under the same
  null, so the dispersion is specific to Sr and not a size effect.

## Review-response analyses (revision_analyses/, 2026-12-05)

No cluster time; all in `revision_analyses/` with a summary in
`revision_analysis_summary.txt`.

- **Seed as a blocking factor** is now the primary model (Methods, Table 3).
  It changes the pooled slopes by less than the third significant figure and
  slightly narrows the CIs (`seed_blocked_regress.csv`). Tg comes out
  +4.0 K/at.%, so §3.2, the conclusion and Table 3 were updated from +4.7.
- **Quench resume bug:** `xr/audit_quench.sh` in the run deck lists the
  affected runs. Excluding the three that re-cross Tg changes every slope by
  <2%, so the pooled results are unaffected; disclosed in the paper.
- **Neighbour regression at peak strain** (not only 20%) and a **300x
  label-permutation null**: Sr-neighbour coefficient 31 SD outside the null,
  Ca 12 SD, icosahedral coefficient 1.8 SD (not significant).
  `neighbour_peak_ico.csv`; added to Methods.
- **Strict full-icosahedron slope** is tessellation-independent: +0.131
  (standard) vs +0.138 (radical) pp per at.%. `strict_full_radical.csv`;
  added to §3.1.
- **Warren-Cowley** parameters all differ from random mixing (p<0.002) except
  Ca-Ca in Sr2.07.
- **Heating 300-900 K** is monotonic for the two compositions heated; the
  conclusion no longer claims "no crystallisation at any composition" from
  heating alone (CNA covers all 63 quenched glasses).
- **Composition equivalence bound:** at 0 Sr, the realised 2.74 at.% vs
  nominal 4.0 at.% alkaline-earth total shifts peak stress by -0.02 GPa
  (tension, CI -0.05..+0.01) and +0.02 (compression, -0.02..+0.07); added to
  §2.1. The benchmark pair confirms the Sr effect at the exact Mg66Zn30
  composition (+0.05 GPa per 1% Sr).

## Corrections made for the external review

- Title now leads with the strontium result.
- Realised formula Mg67.0Zn30.2(Ca,Sr)2.74 stated; nominal label dropped.
- 3.93 A corrected: it is the fcc lattice parameter (Zn-Zn nearest neighbour
  2.78 A), and the Sun/Jang Zn-Zn distances are nearly equal (2.74/2.73 A);
  the potentials differ in Mg-Zn (2.79 vs 2.98 A), so §2.5 and §3.5 no longer
  attribute the icosahedral difference to the zinc reference structure.
- Tg gap corrected to ~250 K (342 K measured [Saksl 2025] vs ~600 K);
  reference [35] updated to Saksl et al., Materials 18 (2025) 2464, which
  reports Tg, modulus and strength. Sun's 620 K relabelled a melting onset.
- Density rise attributed to Sr mass, not radius.
- Peak stress ~1.5x Sun (was 1.4x). Box-size limitation added. Conclusion
  overclaims softened. Pre-submission reference note removed.

## Full-icosahedron definition (corrected)

A full icosahedron is now strictly <0,0,12,0> (no hexagonal faces). The
earlier draft counted <0,0,12,x>, which includes the Z13–Z16 Frank–Kasper
polyhedra; that figure (2.3% in Sr0 at 1 K/ps) is now labelled as such, and
the true full-icosahedron fraction is 0.64%. The face-area threshold barely
changes the full count (0.63% without it); the definition is what matters.
`cross_potential/data/ico_by_definition.csv` gives every fraction under both
definitions, and `ico_definition_test.csv` repeats the Section 3.4
regression under each (the conclusions do not change).

## Cross-potential test (Section 3.5)

The Sr0 glass was re-run with the Mg–Zn–Ca MEAM potential of Jang, Seol and
Lee (Calphad 67 (2019) 101674) under the identical protocol: 10 K/ps (R1) seeds
1–3 and 1 K/ps (R2) seeds 1–2, tension and compression at 310 K.

    pair_coeff * * library_jang.meam Ca Zn Mg CaZnMg.meam Mg Zn Ca

(the two element lists are reverses of each other: library order Ca Zn Mg,
LAMMPS atom types Mg Zn Ca).

- `cross_potential/inputs/` — LAMMPS decks, Slurm submit scripts (sbatch
  only), the type-4 stripping helper and the per-atom analysis script.
- `cross_potential/data/runs_jang/` — melt, quench and relax logs and
  stress–strain curves. Tg is fitted from `quench.log` because the deck's
  `thermo.csv` was empty.
- `cross_potential/data/xpot_raw.csv` — every quantity in Table 5 per seed;
  `xpot_wc.csv` — Warren–Cowley at a common 3.99 Å cutoff.
- Scripts: `scripts/xpot_compare.py` (Table 5), `scripts/fig_xpot.py`
  (Fig. 11), `scripts/ico_definition_test.py`.

Seed coverage under the Jang potential (complete curves): tension R1 s1–s3
and R2 s2 (R2 s1 stopped before the peak); compression R1 s2–s3 and R2 s2.
Per-atom structure is available for R1 s1–s3 and R2 s1–s2. Values at 1 K/ps marked n = 1 in Table 5 are
single seeds. Compression dumps were written under an unexpected name and
were matched to runs by their initial box length L0 (106.979 → R1_s2,
106.969 → R1_s3, 106.921 → R2_s1, 106.885 → R2_s2).

What transfers: vitrification, all cooling-rate directions, the C/T
asymmetry (1.146 vs 1.154), the Ca-neighbour strain effect, alpha(Zn–Zn).
What does not: full-icosahedron fraction (16x), its central species, its
cooling-rate trend, the icosahedral strain coefficient, the weak Mg–Ca and
Mg–Zn alpha signs. Most plausible origin: Zn reference structure (fcc in
Sun et al., hcp in Jang et al.). Only Sr-free glass is tested.

## References

35 entries, numbered in order of first citation. Ten are in *Journal of
Non-Crystalline Solids* (9, 12, 14, 17, 18, 21, 30, 31, 34, 35) and
twenty-one are Elsevier titles. Jang et al. (Calphad) is entry 23. Every
entry is cited and every citation resolves.

## Statistics

Four outcomes are pre-specified as primary (tensile and compressive peak
stress, tensile and compressive modulus); everything else is exploratory.
`tables/bh_correction.csv` holds the eleven Sr-effect regressions with
Benjamini–Hochberg critical values: all eleven survive at FDR 0.05.

Pooled Sr slopes with **95% confidence intervals** (not standard errors):

| outcome | slope per at.% Sr | 95% CI | p |
|---|---|---|---|
| tensile peak stress | +0.031 GPa | +0.012 to +0.050 | 0.002 |
| compressive peak stress | +0.046 GPa | +0.023 to +0.069 | 1.7e-4 |
| tensile modulus | +1.05 GPa | +0.50 to +1.59 | 2.8e-4 |
| compressive modulus | +1.08 GPa | +0.60 to +1.56 | 3.5e-5 |

The Sr x cooling-rate interaction is **not** significant for any mechanical
outcome (p = 0.09, 0.06, 0.63, 0.27) nor for Tg (p = 0.15), so the larger
slopes at slower quenches are reported as a change in resolvability, not as
a demonstrated change in the size of the effect.

`highlights.txt` holds the five highlights as a separate file, each under
the 85-character limit.

## Still to complete before submission

- DOIs for entries 3, 5, 9, 11, 12, 14, 18, 24, 25, 26, 27, 33 and 35,
  and page-range verification against the publisher pages
- Zenodo deposit and its DOI for the data availability statement
