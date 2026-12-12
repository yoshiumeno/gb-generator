GB Generator v1.3 — cubic [001]/[110]/[111] symmetric tilt boundaries
====================================================

Windows / macOS / Linux: Python 3 + Tkinter, NumPy, SciPy, Matplotlib.
Anaconda / Miniconda: use the activated environment with these packages.

Installation (once):
  python -m pip install -r requirements.txt
Launch:
  python gb_gui.py
Windows: start_gb.bat also works if python is on PATH.

1. Select crystal structure (FCC, BCC or SC), element and EAM variant (Mishin or GEAM). The suggested lattice
   constant is editable; it is NOT a potential-specific relaxed value.
   BCC initially selects Fe/GEAM; SC is mainly a geometric teaching model.
   Standard mode restricts FCC/BCC element choices. Enable Allow non-standard
   structures for hypothetical phases; selecting SC enables it automatically.
   Turning advanced mode off from SC returns to FCC. Non-standard combinations
   show a warning. CLI remains unrestricted and prints a warning.
2. Select a rotation axis and boundary preset, or enter coprime nonnegative integers.
   For [001], m >= n and m >= 1. For [110], m or n may be zero, but not both.
   [001]: (1,0) and (1,1) are Sigma 1 references (0 and 90 degrees).
   [110]: (1,0) and (0,1) are Sigma 1 references (0 and 180 degrees).
   The reported angle is the nominal relative rotation, not the reduced
   crystallographic disorientation angle. For [001], plane family (m n 0).
   For [110], the actual common rotation direction is [1 -1 0] and the
   plane normals in the two grains are (+n,+n,m) and (-n,-n,m).
   D=m²+2n², angle=2 atan2(sqrt(2)*n,m), Sigma=odd part of D.
   (m,n)=(1,1): Sigma3(111); (2,1): Sigma3(112); (3,1): Sigma11(113).
   [111]: common axis [1 1 1]; normals (m+n,-m+n,-2n) and
   (m-n,-m-n,2n), reduced by their integer gcd for display.
   D=m²+3n², angle=2 atan2(sqrt(3)*n,m), Sigma=odd part of D.
   (1,0) and (1,1) are Sigma 1 references (0 and 120 degrees).
   (3,1) and (0,1) are Sigma 3, but are NOT coherent {111} twins:
   the tilt boundary normal is perpendicular to [111].
3. nx, ny, nz are repeat counts; nz is for EACH grain. Let p=a*sqrt(m²+n²).
   Lx=nx*p, Ly=ny*a, Lz=2*nz*p+2*gap. Rotation axis [001] maps to lab y;
   the GB normal is lab z. For [110], use p=a*sqrt(D), Lx=nx*sqrt(2)*p,
   Ly=ny*sqrt(2)*a, Lz=2*nz*p+2*gap. The common [1 -1 0] maps to y.
   For [111], Lx=nx*a*sqrt(6D), Ly=ny*a*sqrt(3),
   Lz=2*nz*a*sqrt(2D)+2*gap.
   Two interfaces occur with full PBC.
4. Shift x/y translates grain 2 within the boundary plane. Gap adds extra
   separation at each interface (relative to the original cut, not the exact
   nearest-atom separation). Cutoff removes grain-2 atoms in cross-grain
   pairs at or below the specified distance, including periodic images.
   Zero disables removal. Cutoff must be below the bulk nearest-neighbor
   distance (FCC: a/sqrt(2), BCC: sqrt(3)*a/2, SC: a).
5. Generate / preview shows actual generated positions projected along y.
   Points at different y may overlap in the projection; this is not a slice.
6. Save CONFIG + CSV + PNG + JSON and choose a directory. Existing same-name
   files require confirmation. In mdspass3, stop MD, disable Merge, Read Config,
   choose CONFIG.<structure>_<element>_<arg>_mX_nY (axis110/axis111 tag for [110]/[111]), enable PBC x/y/z and set deformation rates to zero.
   Verify potential, atom count, and cell. Relax before measuring energy.
   Do not start MD if minimum separation is unphysically small.

CLI example:
  python generate_gb.py --element Cu --arg Mishin --m 3 --n 1 --nx 2 --ny 2 --nz 3 --shift-x 0.3 --gap 0.2 --output results
  python generate_gb.py --structure BCC --element Fe --arg GEAM --m 3 --n 1 --output results_bcc
  python generate_gb.py --axis 110 --m 1 --n 1 --output results_twin
  python generate_gb.py --axis 111 --m 3 --n 1 --output results_111
  python generate_gb.py --help
Tests: python test_generator.py

Notes / limitations
- Single-element FCC, BCC and SC; [001], [110] and [111] symmetric tilt.
- Fe, Mo, Ta and W are available as BCC material candidates (GEAM).
  The default lattice constant for W is 3.165 Å.
- crystal_structures.py defines conventional-cell basis coordinates and site
  roles independently of the generator. Role labels are carried internally
  through clipping/removal and counted in JSON. Multi-element CONFIG output
  is NOT yet implemented.
- The conservative rectangular cell uses whole conventional-cell translations
  for all structures; it need not be the smallest possible periodic cell.
- v1.3: 54 new [111] cases, six Sigma-1 bulk checks, 114 exact
  coordinate/group/cell regressions against v1.2; GUI generation and CLI
  output tested. [111] rectangular cells can be large; reduce repeats.
- v1.2: 54 new [110] geometry cases, six [110] Sigma-1 bulk checks,
  60 exact [001] coordinate/group/cell regression cases against v1.1.2.
  Ideal FCC Sigma3(111) has 12 nearest neighbors for every atom (zero gap,
  zero shift, no removal). Linux/Xvfb GUI axis switching and generation tested.
- Output filenames include structure, element and potential variant;
  [110] adds an axis110 tag to avoid overwriting [001] models.
  Different shifts, gaps or repeats for the same combination still share a filename;
  use separate folders to retain those cases.
- Geometry generator retained from the prototype, with input validation, size
  limit (100,000 atoms before removal; candidate-grid limit 4 million),
  and Sigma 1 references.
- Two interfaces need not be equivalent. No energy minimization is performed.
- CONFIG text format checked and coordinates round-tripped; actual loading and
  relaxation in Windows mdspass3 have not yet been tested.
- GUI tested on Linux/Xvfb; no Windows executable supplied.
- No changes to mdspass3 C++ source.

日本語補足：格子定数の初期値は目安です。物性評価では使用するポテンシャルで
完全結晶を緩和して格子定数を求めてください。生成構造は未緩和です。
全方向PBCでは粒界が2面あり、両面の等価性は保証しません。
