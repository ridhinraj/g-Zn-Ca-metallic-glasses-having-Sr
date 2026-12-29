# Finite-size check (Sections 2.3.2 and 3.3, Figs. S1–S2, Table S1)

One glass of Sr0 (`xbig0`) and Sr2.07 (`xbig3`) with 442,368 atoms: the seed-1 55,296-atom
configuration replicated 2 × 1 × 4, melted at 1000 K, quenched at 1 K/ps to 300 K, relaxed
(50 ps NPT + 50 ps NVT) and deformed along z at 310 K and 10⁹ s⁻¹.

```
runs/xbig{0,3}_R2_s1/            quench.log, relax.log, thermo.csv (quench), thermo_relax.csv
runs/mechanics_big/              tensile_* and comp_* : curve (strain, stress in GPa) and LAMMPS log
logs/big_x{0,3}_*.out            job logs; both jobs ended at the 14-day limit during compression
small_box_curves/                the 55,296-atom 1 K/ps curves of x0 (seeds 1, 3) and x3 (seeds 1–3) they are compared with
```

Compression reached 15.7% (Sr0) and 12.4% (Sr2.07) strain before the limit. The per-atom
dumps (written every 1% strain, ~0.3 GB each) are not deposited. `scripts/size_check.py`
rebuilds `tables/size_check_mechanics.csv` from these curves and, given the dumps,
`tables/size_check_strain.csv` and `tables/size_check_strain_fields.npz`.
