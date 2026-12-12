import unittest,tempfile,json,csv
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from generate_gb import generate, composition, save_model
from boundary_geometry import PRESETS,geometry

class TestMulti(unittest.TestCase):
    def test_all_axes(self):
        for st,mat in [('Diamond','Si'),('Zinc blende','SiC')]:
            for ax,cases in PRESETS.items():
                for m,n in cases:
                    with self.subTest(st=st,ax=ax,m=m,n=n):
                        r,g,H,d=generate(m,n,5.43,nx=1,ny=1,nz=1,cutoff=0,structure=st,axis=ax)
                        self.assertEqual(len(r),16*geometry(m,n,ax)['volume'])
                        self.assertLess(d['translation_error'],1e-8)
                        self.assertTrue(np.all((r>=0)&(r<H)))
                        sp,before,after=composition(d,mat)
                        self.assertEqual(before,after)
                        if st=='Zinc blende': self.assertEqual(after['Si'],after['C'])
                        self.assertEqual(len(sp),len(r))
    def test_bulk(self):
        for ax in PRESETS:
            r,g,H,d=generate(1,0,5.43,nx=2,ny=2,nz=2,cutoff=0,structure='Zinc blende',axis=ax)
            sp=np.array(composition(d,'SiC')[0]); tree=cKDTree(r,boxsize=H)
            self.assertAlmostEqual(d['min_after_A'],5.43*np.sqrt(3)/4)
            for i,neighbors in enumerate(tree.query_ball_point(r,5.43*np.sqrt(3)/4+1e-7)):
                self.assertEqual(len(neighbors),5)
                self.assertTrue(all(sp[j]!=sp[i] for j in neighbors if j!=i))
    def test_removal_export(self):
        r,g,H,d=generate(3,1,4.36,nx=1,ny=2,nz=1,cutoff=1.7,structure='Zinc blende')
        sp,before,after=composition(d,'SiC'); self.assertGreater(d['removed'],0)
        self.assertEqual(sum(before.values())-sum(after.values()),d['removed'])
        self.assertFalse(cKDTree(r,boxsize=H).query_pairs(1.7))
        with tempfile.TemporaryDirectory() as f:
            p=save_model(f,r,g,H,d,4.36,'SiC','UNSET','UNSET')
            lines=p.read_text().splitlines(); self.assertEqual(lines[:3],['M','UNSET UNSET',str(len(r))]); self.assertEqual([x.split()[3] for x in lines[8:]],sp)
            tag=p.name.removeprefix('CONFIG.'); xyz=(Path(f)/(tag+'.xyz')).read_text().splitlines(); self.assertEqual(int(xyz[0]),len(r)); self.assertEqual([x.split()[0] for x in xyz[2:]],sp)
            np.testing.assert_allclose([[float(v) for v in x.split()[1:4]] for x in xyz[2:]],r,atol=1e-10)
            data=json.loads((Path(f)/(tag+'.json')).read_text()); self.assertEqual(data['element_counts_after'],after)
            with (Path(f)/(tag+'.csv')).open() as stream:
                rows=list(csv.DictReader(stream))
            self.assertEqual([x['species'] for x in rows],sp)
    def test_custom(self):
        r,g,H,d=generate(1,0,5.,cutoff=0,structure='Zinc blende'); self.assertEqual(composition(d,'Ga,N')[2],{'Ga':len(r)//2,'N':len(r)//2})
if __name__=='__main__':unittest.main()
