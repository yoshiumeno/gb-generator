import tempfile, unittest
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from generate_gb import generate,write_config,validate_material, STRUCTURES

class TestGB(unittest.TestCase):
    def test_111_geometry(self):
        from boundary_geometry import PRESETS, geometry, rotation111
        for m,n in PRESETS['111']:
            geo=geometry(m,n,'111')
            A,B=rotation111(m,n,1),rotation111(m,n,-1)
            for R in (A,B):
                np.testing.assert_allclose(R@R.T,np.eye(3),atol=1e-12)
                self.assertAlmostEqual(np.linalg.det(R),1.)
                np.testing.assert_allclose(R[1],np.ones(3)/np.sqrt(3))
            self.assertAlmostEqual(np.trace(A@B.T),1+2*np.cos(np.deg2rad(geo['angle_deg'])))
            for st,c in [(k,STRUCTURES[k]) for k in ('FCC','BCC','SC')]:
                for a in (2.866,4.049):
                    r,g,H,d=generate(m,n,a,nx=1,ny=2,nz=2,shift=(.37,.13),gap=.15,structure=st,axis='111')
                    self.assertEqual(sum(d['grain_counts_before']),8*len(c.basis)*geo['volume'])
                    self.assertEqual(len(r)+d['removed'],sum(d['grain_counts_before']))
                    self.assertFalse(cKDTree(r,boxsize=H).query_pairs(1.8))
                    self.assertLess(d['translation_error'],1e-8)
        for m,n in [(1,0),(1,1)]:
            for st,c in [(k,STRUCTURES[k]) for k in ('FCC','BCC','SC')]:
                r,g,H,d=generate(m,n,4.,nx=2,ny=2,nz=2,cutoff=0,structure=st,axis='111')
                self.assertAlmostEqual(d['min_after_A'],4*c.nearest_neighbor_ratio)
        self.assertEqual(geometry(3,1,'111')['sigma'],3)
        self.assertEqual(geometry(5,1,'111')['sigma'],7)

    def test_110_geometry(self):
        from boundary_geometry import PRESETS, geometry, rotation110
        for st,crystal in [(k,STRUCTURES[k]) for k in ('FCC','BCC','SC')]:
            for m,n in PRESETS['110']:
                geo=geometry(m,n,'110')
                A,B=rotation110(m,n,1),rotation110(m,n,-1)
                for R in (A,B):
                    np.testing.assert_allclose(R@R.T,np.eye(3),atol=1e-12)
                    self.assertAlmostEqual(np.linalg.det(R),1.)
                self.assertAlmostEqual(np.trace(A@B.T),1+2*np.cos(np.deg2rad(geo['angle_deg'])))
                np.testing.assert_allclose(A[1],B[1])
                for a in (2.866,4.049):
                    with self.subTest(st=st,m=m,n=n,a=a):
                        r,g,H,d=generate(m,n,a,nx=1,ny=2,nz=2,shift=(.37,.13),gap=.15,structure=st,axis='110')
                        self.assertEqual(sum(d['grain_counts_before']),8*len(crystal.basis)*geo['volume'])
                        self.assertEqual(d['atoms']+d['removed'],sum(d['grain_counts_before']))
                        self.assertTrue(np.all((r>=0)&(r<H)))
                        self.assertFalse(cKDTree(r,boxsize=H).query_pairs(1.8))
                        self.assertLess(d['translation_error'],1e-8)
        for m,n,sig,plane in [(1,1,3,(1,1,1)),(2,1,3,(1,1,2)),(3,1,11,(1,1,3)),(4,1,9,(1,1,4)),(1,2,9,(2,2,1))]:
            d=geometry(m,n,'110'); self.assertEqual((d['sigma'],d['plane']),(sig,plane))

    def test_110_sigma1_and_twin(self):
        for st,c in [(k,STRUCTURES[k]) for k in ('FCC','BCC','SC')]:
            for m,n in [(1,0),(0,1)]:
                r,g,H,d=generate(m,n,4.,nx=2,ny=2,nz=2,cutoff=0,structure=st,axis='110')
                self.assertAlmostEqual(d['min_after_A'],4*c.nearest_neighbor_ratio)
        r,g,H,d=generate(1,1,4.,nx=2,ny=2,nz=2,cutoff=0,axis='110')
        self.assertAlmostEqual(d['min_after_A'],4/np.sqrt(2))
        # All atoms in the ideal coherent twin have 12 nearest neighbors.
        counts=cKDTree(r,boxsize=H).query_ball_point(r,4/np.sqrt(2)+1e-7,return_length=True)
        np.testing.assert_array_equal(counts,13)

    def test_material_warnings(self):
        from generate_gb import material_warning
        self.assertEqual(material_warning("BCC", "W"), "")
        self.assertEqual(material_warning("FCC", "Al"), "")
        self.assertIn("Non-standard", material_warning("BCC", "Al"))
        validate_material("W", "EAM", "GEAM")

    def test_geometry(self):
        for m,n in [(1,0),(1,1),(3,1),(2,1),(5,1),(3,2),(4,1),(7,1),(5,2),(6,1)]:
            for a in [4.049,3.61]:
                with self.subTest(m=m,n=n,a=a):
                    r,g,H,d=generate(m,n,a,nx=1,ny=2,nz=2,shift=(.37,.13),gap=.15)
                    self.assertEqual(sum(d['grain_counts_before']),32*(m*m+n*n))
                    self.assertEqual(len(r)+d['removed'],sum(d['grain_counts_before']))
                    self.assertTrue(np.all((r>=0)&(r<H)))
                    self.assertFalse(cKDTree(r,boxsize=H).query_pairs(1.8))
                    self.assertLess(d['translation_error'],1e-8)
    def test_all_structures(self):
        for structure,crystal in [(k,STRUCTURES[k]) for k in ('FCC','BCC','SC')]:
            for m,n in [(1,0),(1,1),(3,1),(2,1),(5,1),(3,2),(4,1),(7,1),(5,2),(6,1)]:
                for a in [2.866,4.049]:
                    with self.subTest(structure=structure,m=m,n=n,a=a):
                        r,g,H,d=generate(m,n,a,nx=1,ny=2,nz=2,shift=(.37,.13),gap=.15,structure=structure)
                        self.assertEqual(sum(d['grain_counts_before']),8*len(crystal.basis)*(m*m+n*n))
                        self.assertEqual(len(r)+d['removed'],sum(d['grain_counts_before']))
                        self.assertTrue(np.all((r>=0)&(r<H)))
                        self.assertFalse(cKDTree(r,boxsize=H).query_pairs(1.8))
                        self.assertLess(d['translation_error'],1e-8)
                        self.assertEqual(d['basis_role_counts'], {'A':len(r)})
    def test_sigma1_bulk(self):
        for structure,crystal in [(k,STRUCTURES[k]) for k in ('FCC','BCC','SC')]:
            r,g,H,d=generate(1,0,4.,nx=2,ny=2,nz=2,cutoff=0,structure=structure)
            self.assertAlmostEqual(d['min_after_A'],4*crystal.nearest_neighbor_ratio)
            self.assertEqual(d['removed'],0)
    def test_bcc_config(self):
        r,g,H,d=generate(3,1,2.866,structure='BCC')
        with tempfile.TemporaryDirectory() as f:
            p=Path(f)/'CONFIG'; write_config(p,r,g,H,2.866,'Fe','EAM','GEAM')
            self.assertEqual(p.read_text().splitlines()[:3],['Fe','EAM GEAM',str(len(r))])
    def test_default(self):
        r,g,H,d=generate(3,1)
        self.assertEqual(d['atoms'],944)
    def test_config(self):
        r,g,H,d=generate(3,1,3.61)
        with tempfile.TemporaryDirectory() as f:
            p=Path(f)/'CONFIG'; write_config(p,r,g,H,3.61,'Cu','EAM','Mishin'); lines=p.read_text().splitlines()
            self.assertEqual(lines[:3],['Cu','EAM Mishin',str(len(r))]); self.assertTrue(all(x.split()[3]=='Cu' for x in lines[8:]))
    def test_invalid(self):
        for args in [dict(m=4,n=2),dict(m=3,n=1,cutoff=3),dict(m=3,n=1,nx=0),dict(m=3,n=1,shift=(float('nan'),0))]:
            with self.assertRaises(ValueError):generate(**args)
        with self.assertRaises(ValueError): validate_material('Ag','EAM','Mishin')
if __name__=='__main__':unittest.main(verbosity=2)
