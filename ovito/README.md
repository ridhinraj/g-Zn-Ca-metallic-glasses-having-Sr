# OVITO rendering package

The three dump files carry every per-atom quantity used in the paper, so OVITO
can colour-code any of them without re-running the analysis. Column meanings
are documented at the top of render_ovito.py.

Why this is not already rendered: OVITO's Python module needs a Vulkan driver
to rasterise, and none was installable in the environment the analysis ran in.
The analysis pipeline itself works fine there; only rendering does not. On your
own machine (or any desktop OVITO install) the script below produces the images
directly.

    pip install ovito
    python3 render_ovito.py

It writes nine PNGs at 190 mm / 1000 dpi, matching the Elsevier artwork spec
used by the other figures:

  ovito_species_x0, _x3          Mg/Zn/Ca/Sr in a 15 A slab
  ovito_icosahedral_x0, _x3      only icosahedral-like atoms, coloured by species
  ovito_strain_x0, _x3           local shear strain at 20% tensile strain
  ovito_stress_x0, _x3           per-atom axial stress at 8% tensile strain
  ovito_Sr_shell_x3              Sr atoms plus their first coordination shell

You can equally open the dumps in the OVITO desktop GUI and colour-code by
eta, szz, vol, cn, ico, family, nSr or nCa interactively.

NOTE on szz: the column is already divided by each atom's own Voronoi cell
volume, not by the mean atomic volume. Using the mean inflates Sr stresses by
46%, because Sr cells average 31.7 A^3 against a sample mean of 21.7 A^3.
