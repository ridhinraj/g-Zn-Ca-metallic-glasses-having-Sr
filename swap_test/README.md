# Chemical-swap test (Sections 2.3.3 and 3.4.1, Fig. 11, Tables S2–S3)

Relaxed 1 K/ps glasses (55,296 atoms, seeds 1–3) relabelled in place, then minimised, relaxed
for 50 ps in NPT at 300 K and 0 bar, and deformed at 310 K and 10⁹ s⁻¹.

| run | source glass | relabelling |
|-----|--------------|-------------|
| `xk0`  | Sr0    | none (control) |
| `xk3`  | Sr2.07 | none (control) |
| `xc2s` | Sr0    | random Ca → Sr, count matched to the Sr2.07 glass of the same seed |
| `xs2c` | Sr2.07 | every Sr → Ca |

```
runs/x*_R2_s*/relabel_relax.log    LAMMPS log of the relabel, minimisation and relaxation (input echoed)
runs/x*_R2_s*/thermo_relax.csv     thermo output of the relaxation (potential energy, volume, ...)
mechanics/{tensile,comp}_x*_R2_s*/ stress–strain curve and LAMMPS log
```

`scripts/swap_test.py` rebuilds `tables/swap_test_values.csv` and
`tables/swap_test_contrasts.csv`; the full-icosahedron counts need the relaxed structures,
which are not deposited.
