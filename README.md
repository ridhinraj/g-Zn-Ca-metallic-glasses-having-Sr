# Sr-for-Ca substitution in Mg–Zn–Ca metallic glasses

Molecular-dynamics data, analysis scripts and figures for a study of
strontium substitution for calcium in Mg–Zn–Ca biodegradable metallic
glasses. This repository is the data record for the accompanying paper
(see **Citing this work** below).

The study asks how replacing calcium by strontium changes the strength,
stiffness and glass-transition temperature of the glass, what atomic-scale
feature controls the change, and which of those findings survive a change of
interatomic potential. The short answer: strontium raises strength and
modulus by 6–8%, far less than thermal history does; the gain tracks the
number of strontium and calcium neighbours around each atom rather than any
icosahedral-cluster population; exchanging Sr and Ca labels in a relaxed
glass leaves it weaker than both parent glasses, by 15–20% against the parent
of its composition, so the gain needs Sr in the
local environment it formed during the quench; an eightfold larger box
reproduces the strength and the Sr gain; and across two independently fitted
potentials the mechanical response and the chemical-neighbour effect
reproduce, while the icosahedral statistics do not.

## System and protocol

- 2NN MEAM potential (Sun et al., *Sci. Rep.* 10 (2020) 2515) for Mg–Zn–Ca–Sr.
- 55,296 atoms; seven compositions from 0 to 2.07 at.% Sr at a nearly
  constant Ca + Sr total; three cooling rates (10, 1, 0.1 K/ps); three
  independent seeds of each.
- Each relaxed glass deformed in uniaxial tension and compression at 310 K
  and 10⁹ s⁻¹ to 20% strain (63 glasses, 126 deformation runs).
- The strontium-free glass is repeated with a second Mg–Zn–Ca potential
  (Jang, Seol & Lee, *Calphad* 67 (2019) 101674) under the identical
  protocol, to test which results depend on the parameter set.
- Finite-size check: one 442,368-atom glass (8× the standard box) of Sr0 and
  Sr2.07 at 1 K/ps, deformed in tension and compression (`size_check/`).
- Chemical-swap test: Sr ↔ Ca labels exchanged in relaxed 1 K/ps glasses of
  Sr0 and Sr2.07 without moving any atom, with unmodified controls, three
  seeds each, relaxed 50 ps and deformed (`swap_test/`).

## Repository layout

```
figures/            Figs 1–13 and Figs S1–S2 (.pdf vector + .png)
tables/             source data for every figure and table (CSV, one .npz)
scripts/            Python used to produce the figures and tables
cross_potential/    the second-potential (Jang) test: inputs, logs, curves, data
revision_analyses/  additional statistical analyses and their summary
ovito/              per-atom dumps and the OVITO render script for the atomistic renders
size_check/         442,368-atom runs: curves, LAMMPS logs, thermo; small-box curves they are compared with
swap_test/          Sr/Ca label-swap runs: relabel + relax logs, thermo, tension and compression curves
highlights.txt      the paper's highlights
```

## Composition labels

Compositions are named by measured Sr content in the paper; the raw run IDs
(`x0`…`x6`) are not ordered by Sr. Files in `tables/` and `ovito/` use the
run IDs; this is the key.

| Label  | Sr (at.%) | run ID |
|--------|-----------|--------|
| Sr0    | 0.000     | x0 |
| Sr0.36 | 0.363     | x4 |
| Sr0.67 | 0.673     | x1 |
| Sr1.01 | 1.010     | x5 |
| Sr1.35 | 1.347     | x2 |
| Sr1.71 | 1.707     | x6 |
| Sr2.07 | 2.066     | x3 |

The realised mean formula is Mg₆₇.₀Zn₃₀.₂(Ca,Sr)₂.₇₄; results are reported
against the measured Sr content of Table 1.

## Figures and tables

| Figure | File | Content |
|--------|------|---------|
| 1  | `Fig1_schematic`          | simulation workflow |
| 2  | `Fig2_rdf_csro`           | partial RDFs and Warren–Cowley short-range order |
| 3  | `Fig3_structure`          | Voronoi short-range order |
| 4  | `Fig4_glass_transition`   | glass transition on cooling, and the dilation with Sr |
| 5  | `Fig5_heating`            | heating run |
| 6  | `Fig6_stress_strain`      | stress–strain curves |
| 7  | `Fig7_Sr_effect`          | strength and modulus vs Sr |
| 8  | `Fig8_strain_maps`        | local strain fields |
| 9  | `Fig9_localization`       | strain localisation and strength |
| 10 | `Fig10_neighbour_effects` | neighbour-resolved strain and stress |
| 11 | `Fig11_swap_test`         | chemical-swap test: strength, icosahedra |
| 12 | `Fig12_cross_potential`   | the two potentials compared on the Sr-free glass |
| 13 | `Fig13_strain_rate`       | strain-rate dependence |
| S1 | `FigS1_size_check`        | stress–strain curves, 442,368 vs 55,296 atoms |
| S2 | `FigS2_large_box_strain`  | local-strain maps of the 442,368-atom glasses |

Each figure is provided as a vector `.pdf` and a raster `.png`.
`Extra_atomistic_render` is an atomistic render that the paper does not use.
Source data for every panel is in `tables/`; Tables 1–6 in the paper and
Tables S1–S3 of the Supplementary data are built from the same files. In an
earlier version of this repository the cross-potential and strain-rate
figures were numbered 11 and 12; they are now 12 and 13.

## Reproducing the analysis

The scripts in `scripts/` read the CSV/NPZ files in `tables/` (and the dumps
referenced there) and regenerate the figures and tables; `jncs_data.py` and
`jncs_atoms.py` are the shared loaders, `jncs_style.py` the plotting style.
They need Python 3 with NumPy, pandas, SciPy and Matplotlib; the radical
Voronoi step (`radical_voronoi.py`, `run_radical.py`) uses OVITO. The
cross-potential quantities are rebuilt by `scripts/xpot_compare.py` and
`scripts/fig_xpot.py` from the data under `cross_potential/`.

## Data notes

- **Glass-transition temperature** is available for 55 of the 63 quenches.
  Eight quench logs lost the volume–temperature record below ~460 K when
  jobs were restarted; the structures themselves are complete. `tables/tg_refit.csv`
  records, per run, which log was used and the fit window covered.
- **Free volume** is reported as a negative result: its correlation with
  peak stress under standard Voronoi tessellation disappears under the
  radical (Laguerre) construction that accounts for atomic size
  (`tables/radical_vs_standard.csv`).
- **Chemical short-range order** uses a 3.99 Å cutoff (first minimum of the
  total g(r)). This lies inside the Sr–Sr contact distance, so Warren–Cowley
  parameters are quoted only for pairs it contains (`tables/csro_v2.csv`), and
  the Sr–Sr arrangement is instead a neighbour count against size-matched
  label-permutation nulls (`tables/csro_null.csv`): strontium is about twice
  as dispersed as chance, specific to Sr and not a size effect.
- **Full icosahedra** are counted strictly as ⟨0,0,12,0⟩; the broader
  ⟨0,0,12,x⟩ count also includes Z13–Z16 Frank–Kasper polyhedra.
  `cross_potential/data/ico_by_definition.csv` gives both.
- **Cross-potential seed coverage (Jang):** complete stress–strain curves for
  tension R1 s1–s3 and R2 s2, and compression R1 s2–s3 and R2 s2; per-atom
  structure for R1 s1–s3 and R2 s1–s2. Values based on a single seed are
  marked in Table 5. `cross_potential/` holds the LAMMPS inputs, logs, curves
  and the derived quantities.

- **Finite-size check:** the large boxes were quenched from 1000 K (not
  1400 K) to fit the 14-day queue limit; the cooling rate through T_g is the
  same. Large-box compression stopped at 15.7% (Sr0) and 12.4% (Sr2.07)
  strain, so compressive flow stress is not available for them. Small-box
  Sr0 seed 2 curves are not in the comparison set (two Sr0 seeds).
- **Swap test:** `k0`/`k3` are the Sr0/Sr2.07 controls, `c2s` the Sr0
  structure with Ca→Sr (count matched to the Sr2.07 seed), `s2c` the
  Sr2.07 structure with Sr→Ca. The swapped glasses sit 6.2–6.5 meV/atom
  above the control of the same composition.

## Statistics

Four outcomes are pre-specified as primary (tensile and compressive peak
stress, tensile and compressive modulus); all other analyses are
exploratory. Strontium effects are estimated with the three seeds as a
blocking factor and cooling rate as a fixed factor. Pooled slopes per at.% Sr:

| Outcome | Slope | 95% CI | p |
|---------|-------|--------|---|
| tensile peak stress     | +0.031 GPa | 0.014–0.047 | 5e-4 |
| compressive peak stress | +0.046 GPa | 0.025–0.068 | 7e-5 |
| tensile modulus         | +1.05 GPa  | 0.58–1.52   | 4e-5 |
| compressive modulus     | +1.08 GPa  | 0.67–1.48   | 2e-6 |
| glass transition        | +4.0 K     | 1.5–6.6     | 3e-3 |

The eleven strontium-effect regressions survive Benjamini–Hochberg
correction at a false-discovery rate of 0.05 (`revision_analyses/bh_correction.csv`),
and the Sr × cooling-rate interaction is not significant for any outcome.
`revision_analyses/` holds the seed-blocked regressions, the peak-strain and
permutation-null checks on the neighbour analysis, and the radical-tessellation
icosahedron counts, with a summary in `revision_analysis_summary.txt`.

## Citing this work

Accompanying paper:

> Ridhin V Raj, Shafeeque C P, Aparna Zagabathuni. *Strontium-for-calcium
> substitution in Mg–Zn–Ca metallic glasses: strengthening correlates with
> local chemistry, not icosahedral order.* Submitted to *Journal of
> Non-Crystalline Solids*.

See `CITATION.cff` (GitHub shows a "Cite this repository" button). Please
cite both the accompanying paper and this repository. This repository is
archived on Zenodo at [10.5281/zenodo.24854569](https://doi.org/10.5281/zenodo.24854569);
the paper DOI will be added on publication.

## License

Released under [CC-BY-4.0](LICENSE). The Mg–Zn–Ca–Sr and Mg–Zn–Ca MEAM
parameter files are redistributed from their original publications, cited
above; please cite those works if you use the potentials.
