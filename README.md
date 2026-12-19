# GB Generator

[日本語](README_ja.md) | [Student tutorial (English PDF)](docs/GB_Generator_Tutorial_en.pdf) | [学生演習用 PDF](docs/GB_Generator_Tutorial.pdf)

A Python/Tkinter tool for generating atomistic **symmetric tilt grain boundaries** in cubic crystals. Developed for teaching and initial-structure preparation alongside [mdspass3](https://github.com/yoshiumeno/mdspass3), with Extended XYZ export for independent workflows.

![GB Generator v1.5 running on Linux](docs/screenshot.png)

## Download and run (v1.5)

Download `gb_generator_v1_5.zip` from the [v1.5 release](https://github.com/yoshiumeno/gb-generator/releases/tag/v1.5), extract it, and open a terminal in the `gb_generator` folder. Python 3 with Tkinter is required. On Windows, an Anaconda Prompt or a Python installation with Tkinter works; on Linux, install `python3-tk` if needed.

```sh
python -m pip install -r requirements.txt
python gb_gui.py
```

On Windows, `start_gb.bat` is also available if Python is on PATH. No compiled executable is included. Start with the [student tutorial](docs/GB_Generator_Tutorial_en.pdf).

## Supported structures

| Structure | Material presets |
| --- | --- |
| FCC | Al, Cu, Ni, Au, Ag, Pd, Pt |
| BCC | Fe, Mo, Ta, W |
| SC | Custom / geometric reference |
| Diamond | Si, Ge, C |
| Zinc blende | 3C-SiC, GaAs, ZnS |
| Rock salt | MgO, NaCl, CaO |
| B2 | NiAl, CsCl |
| Ideal cubic perovskite | SrTiO3, BaTiO3, KTaO3 |

All support the [001], [110] and [111] rotation-axis families. Select a boundary preset or enter integer parameters m,n. Custom material mappings are available through advanced mode; specify the lattice constant explicitly. The common [110] axis used internally is [1 -1 0]. The nominal rotation angle is not necessarily the minimum disorientation angle.

## Workflow

1. Select crystal structure, material, lattice constant and boundary geometry.
2. Set cell repeats (nz is per grain), in-plane shift, extra gap and optional removal cutoff.
3. Click **Generate / preview** and inspect the atom count, minimum distance and composition.
4. Save CONFIG, Extended XYZ, CSV, PNG and JSON. Use separate output folders for different settings to prevent overwrites.

The rotation axis is along laboratory y, and the boundary normal is along z. With full periodicity there are two interfaces. Preview is a projection along y, not a slice.

## Command line and tests

```sh
python generate_gb.py --structure FCC --element Al --axis 001 --m 3 --n 1 --output results
python generate_gb.py --structure "Zinc blende" --element SiC --axis 110 --m 1 --n 1 --nx 1 --ny 2 --nz 2 --output sic
python generate_gb.py --help
python -m unittest -v
```

## Important limitations

- Structures are unrelaxed initial configurations; no energy minimization is performed. Check interatomic distances before running MD.
- Sigma describes the parent cubic Bravais lattice, not necessarily matching of chemical sites. The two interfaces need not be equivalent.
- Cell translations are conservative, not necessarily minimal. Limits: 100,000 atoms before removal, m,n <= 100, candidate grid <= 4 million.
- The optional scalar cutoff deletes conflicting atoms from grain 2. It does not guarantee stoichiometry, charge neutrality or physically reasonable bonding. New complex structures default to no deletion.
- Preset lattice constants are approximate. CONFIG potential metadata is not a compatibility guarantee; `UNSET UNSET` is a geometry template only. Extended XYZ is recommended for independent workflows.
- Ideal cubic structures only; no twist, general asymmetric boundaries, noncubic distortion or core-shell model generation.
- Automated tests and GUI generation have been checked in Linux. Windows/macOS GUI operation and mdspass3 loading/relaxation have not been independently verified for this release.

See [CHANGELOG](CHANGELOG.md) and [technical notes for earlier versions](docs/history/README.txt).

## License and Terms of Use

This software is freely available for:

- Academic research
- Education and personal learning
- Internal industrial research and development
- In-house technical training

No registration or prior permission is required for these purposes.

Users may modify the source code for their own use or for internal use within their organization. Redistribution of the software, including modified versions, is subject to the terms specified in the LICENSE file.

Resale and incorporation into commercial products require prior written permission.

Educational materials accompanying the software are subject to separate terms of use.

Third-party libraries and components remain subject to their respective licenses.

### Citation

If you use this software in your research, we encourage you to acknowledge or cite it in your publications.

### Disclaimer

The software is provided as is, without warranty. Users are responsible for verifying the accuracy and suitability of the simulation results.

For further information, please refer to the LICENSE file.
