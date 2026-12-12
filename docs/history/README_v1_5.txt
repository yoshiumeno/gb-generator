GB Generator v1.5 — final planned cubic symmetric tilt extension
Read this file first, then README_v1_4.txt and README.txt for earlier details.
Start: python -m pip install -r requirements.txt
       python gb_gui.py
Windows: start_gb.bat (Python must be on PATH).

New conventional cubic structures and material presets:
Rock salt (FCC Bravais, 8 atoms): MgO, NaCl, CaO.
B2 (primitive cubic Bravais, 2 atoms): NiAl, CsCl.
Perovskite (primitive cubic Bravais, 5 atoms): SrTiO3, BaTiO3, KTaO3.
Perovskite basis: A at (0,0,0), B at (1/2,1/2,1/2), O at the three face centers.
Advanced custom material mapping is in alphabetical role order: A,B or A,B,O.
Use an explicit lattice constant for custom materials. Preset constants are
approximate, not potential-specific equilibrium values. Perovskite is ideal cubic,
not tetragonal, orthorhombic, tilted-octahedra or ferroelectric relaxed structure.
All eight structures support all three axis families [001], [110], [111].
Sigma refers to the cubic parent Bravais lattice, not species-site matching.
Even Sigma 1 may have a chemical/ordering interface in a decorated crystal.

New structures default to no atom deletion and UNSET UNSET potential metadata.
No mdspass3 compatibility guarantee. Extended XYZ is recommended for independent
geometry workflows. Plot markers: A circle, B cross, O triangle; colors = grains.
An optional common distance cutoff removes grain-2 atoms; it does not guarantee
stoichiometry, neutral charge, physically valid termination, or relaxed stability.
Check the minimum distance and composition before using any model in MD.
Limits unchanged: 100,000 atoms, m,n <= 100, candidate grid <= 4 million.

Examples:
python generate_gb.py --structure "Rock salt" --element MgO --axis 110 --m 1 --n 1 --output mgo
python generate_gb.py --structure B2 --element NiAl --m 3 --n 1 --output nial
python generate_gb.py --structure Perovskite --element SrTiO3 --m 3 --n 1 --output sto
python generate_gb.py --structure Perovskite --element Pb,Zr,O --a 4.15 --m 3 --n 1 --output custom

Tests: python -m unittest -v
19 test methods passed, including 84 new preset cases, bulk nearest-neighbor
coordination, custom ternary composition, XYZ/CONFIG/JSON consistency.
Tkinter generation tested on Linux/Xvfb for all three new structures and FCC.
Windows and MD relaxation not tested. No changes to mdspass3 itself.
