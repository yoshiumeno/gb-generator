"""Cubic conventional cells. Basis entries: (site role, fractional x,y,z).
A role can later be mapped to an element independently of the geometry.
"""
from dataclasses import dataclass
import math
import numpy as np

@dataclass(frozen=True)
class CubicStructure:
    basis: tuple
    nearest_neighbor_ratio: float
    denominator: int = 2

    @property
    def residues(self):
        return {tuple(round(x*self.denominator) for x in row[1:]): row[0] for row in self.basis}

    def select_sites(self, grid):
        """Return lattice-grid coordinates and basis roles in grid order."""
        rem = grid % self.denominator
        roles = np.full(len(grid), '', dtype='U8')
        for residue, role in self.residues.items():
            roles[np.all(rem == residue, axis=1)] = role
        mask = roles != ''
        return grid[mask], roles[mask]

STRUCTURES = {
    'FCC': CubicStructure((('A',0,0,0),('A',0,.5,.5),('A',.5,0,.5),('A',.5,.5,0)), 1/math.sqrt(2)),
    'BCC': CubicStructure((('A',0,0,0),('A',.5,.5,.5)), math.sqrt(3)/2),
    'SC': CubicStructure((('A',0,0,0),), 1.0),
}

# The second FCC sublattice is displaced by (1/4,1/4,1/4).
_fcc = STRUCTURES['FCC'].basis
STRUCTURES['Diamond'] = CubicStructure(_fcc + tuple(('A',x+.25,y+.25,z+.25) for _,x,y,z in _fcc), math.sqrt(3)/4, 4)
STRUCTURES['Zinc blende'] = CubicStructure(_fcc + tuple(('B',x+.25,y+.25,z+.25) for _,x,y,z in _fcc), math.sqrt(3)/4, 4)

# Conventional cubic cells; site roles are in alphabetical order for mapping.
STRUCTURES['Rock salt'] = CubicStructure(_fcc + tuple(('B',(x+.5)%1,y,z) for _,x,y,z in _fcc), .5)
STRUCTURES['B2'] = CubicStructure((('A',0,0,0),('B',.5,.5,.5)), math.sqrt(3)/2)
STRUCTURES['Perovskite'] = CubicStructure((('A',0,0,0),('B',.5,.5,.5),('O',.5,.5,0),('O',.5,0,.5),('O',0,.5,.5)), .5)
