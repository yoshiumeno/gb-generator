GB Generator v1.4 — additions (read together with README.txt for earlier features)

Run: python -m pip install -r requirements.txt
     python gb_gui.py

Diamond: Si, Ge, C. Zinc blende: 3C-SiC, GaAs, ZnS.
All three axis families [001], [110], [111] are available.
The conventional FCC basis plus its (1/4,1/4,1/4)-shifted copy
is used. Diamond has one role A; zinc blende has A and B.
Advanced mode permits custom material symbols, e.g. Ga,N for zinc blende;
set the lattice constant manually. The listed constants are approximate.
Sigma refers to the parent cubic Bravais lattice, not the full decorated
crystal; even Sigma 1 does not guarantee a defect-free interface.

For the new structures the initial removal cutoff is zero (off).
A single scalar cutoff may be enabled; grain 2 atoms conflicting with grain 1
are removed. This does not preserve stoichiometry or guarantee valid bonds.
Before/after composition is displayed and saved in JSON. Plot colors identify
grains and marker shapes distinguish roles A and B. All structures are unrelaxed.

New output: Extended XYZ (.xyz), including orthogonal cell, Cartesian positions
in Angstrom, periodic flags, species, grain and site_role. CSV includes species
and site_role. JSON includes role mapping and elemental counts before/after.
CONFIG uses M on the first line for multiple species and per-atom species.
New structures default to UNSET UNSET in the potential line: CONFIG is only a
geometry template until a suitable potential/ARG is assigned. No simulation
compatibility is asserted or tested. Use XYZ for independent geometry workflows.

CLI example:
python generate_gb.py --structure "Zinc blende" --element SiC --axis 110 --m 1 --n 1 --nx 1 --ny 2 --nz 2 --output sic
python generate_gb.py --structure Diamond --element Si --axis 001 --m 3 --n 1 --output si
python generate_gb.py --structure "Zinc blende" --element Ga,N --a 4.5 --m 3 --n 1 --output custom

Tests: python -m unittest -v
Previous geometry tests retained for FCC/BCC/SC; new tests cover all 56
Diamond/zinc-blende presets, bulk tetrahedral coordination, species-aware
export, cutoff removal and custom mapping. No energy minimization performed.
