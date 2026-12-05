# Cross-potential validation — Jang/Seol/Lee Mg–Zn–Ca

Tests whether the chemical-neighbour mechanism of §3.4 is a property of the
glass or of Sun et al.'s parameter file. Everything matches the main series
except one line: the potential.

## Install (from `~/W1`)

```
mkdir -p jang
# copy this folder's contents into ~/W1/jang/
cp /path/to/library_jang.meam potentials/library_jang.meam   # NOT library.meam
cp /path/to/CaZnMg.meam       potentials/CaZnMg.meam
python3 jang/j00_strip_type4.py          # writes configs_jang/start_s{1,2,3}.data
bash jang/submit_all_jang.sh             # six jobs
```

**Do not let Jang's file land on `potentials/library.meam`.** That name
already belongs to the Sun potential and overwriting it would corrupt every
future run of the main series.

## The one line that matters

```
pair_coeff * * potentials/library_jang.meam Ca Zn Mg potentials/CaZnMg.meam Mg Zn Ca
```

`CaZnMg.meam` indexes `1=Ca 2=Zn 3=Mg`, so the list after the **library**
file is `Ca Zn Mg`. The list after the **parameter** file maps LAMMPS atom
types in order, and the data files are `1=Mg 2=Zn 3=Ca`, so that list is
`Mg Zn Ca`. The two orderings are reverses of each other. Writing the same
order in both halves runs Ca parameters on Mg atoms and raises no error.

## What runs

Six jobs: seeds 1–3 at 10 K/ps and 1 K/ps. Each carries one seed from melt
through quench, relax and both mechanical tests.

| | steps | ~hours at 40 tasks |
|---|---|---|
| melt, 20 ps settle + 50 ps ramp + 100 ps hold, **0.5 fs** | 340,000 | 5.7 |
| quench R1 (10 K/ps) | 110,000 | 1.8 |
| quench R2 (1 K/ps) | 1,100,000 | 18.4 |
| relax, 50 ps NPT + 50 ps NVT | 100,000 | 1.7 |
| tension + compression | 400,000 | 6.7 |

R1 job ≈ 16 h, R2 job ≈ 33 h. The submit script requests 2 days, which R2
needs. 0.1 K/ps is deliberately excluded: it would be 194 h per seed.

Outputs go to `runs_jang/` and `configs_jang/`; nothing is written into the
main series' trees.

## Starting configuration

The Jang runs start from the existing Sr-free glasses
`configs/for_mechanics/x0_R1_s{1,2,3}.data`, stripped of the vestigial
fourth atom type (x0 contains no Sr). They are then melted at 1400 K for
150 ps, which erases all memory of the Sun-potential structure. Identical
starting coordinates and identical atom identities make the potential the
only variable in the comparison.

## What to compare afterwards

Primary — does the mechanism reproduce?

1. Falk–Langer local shear strain regressed on Ca-neighbour count within
   4 Å. Main series: **−7.8% of the sample mean in tension, −7.4% in
   compression**, measured in Sr0 itself.
2. The full-icosahedron coefficient after Ca neighbour count is controlled
   for. Main series: **+0.09 in Sr0**, i.e. not significant.

If both reproduce, the §3.4 finding is not potential-specific.

Secondary — expected to differ, and that is fine:

3. Voronoi cluster fractions under the 1% face threshold. The paper already
   states these are potential-specific.
4. Tg from the V–T two-line fit. Main series at 1 K/ps: **596 K**.
5. Peak stress and modulus. Main series Mg₆₆Zn₃₀Ca₄: **1.25 GPa tensile
   peak, 29.7 GPa tensile modulus**.

The analysis scripts in `scripts/` of the submission package run unchanged
on `runs_jang/` once the paths are pointed at it.

## Melt stability

Jang's Zn–Zn equilibrium separation is 2.77 Å against Sun's 3.93 Å, because
Sun references Zn to fcc and Jang to hcp. A glass equilibrated under Sun
therefore hands Jang badly strained Zn pairs, and in the 1400 K liquid that
produced `ERROR: Lost atoms` in two of three first-attempt seeds.

The melt therefore runs at 0.5 fs with a wider neighbour skin and a 20 ps
displacement-limited NVE settle before any thermostat. The quench and
everything after run at the campaign's 1 fs. `submit_jang.sh` also retries
the quench up to six times from the newest 50,000-step checkpoint, so a
stochastic loss costs minutes rather than the job.

## Risk

Jang et al. fitted for Mg–Zn–Ca alloys in the dilute formability regime.
At 30 at.% Zn this composition is well outside that range, so the melt may
crystallise on quench where the Sun potential vitrifies. Check the R1 jobs
first: if `runs_jang/R1_s1/thermo.csv` shows a latent-heat step in the
potential energy, the comparison cannot be made and that is itself a result
worth one sentence in §3.5.
