import unittest,tempfile,json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from generate_gb import generate, composition, save_model, STRUCTURES, MATERIALS
from boundary_geometry import PRESETS,geometry

class TestV15(unittest.TestCase):
    cases=[('Rock salt','MgO',{'Mg':1,'O':1}),('B2','NiAl',{'Ni':1,'Al':1}),('Perovskite','SrTiO3',{'Sr':1,'Ti':1,'O':3})]
    def test_all_presets(self):
        for st,mat,ratio in self.cases:
            for ax,ps in PRESETS.items():
                for m,n in ps:
                    with self.subTest(st=st,ax=ax,m=m,n=n):
                        r,g,H,d=generate(m,n,MATERIALS[mat],1,1,1,0,structure=st,axis=ax)
                        self.assertEqual(len(r),2*len(STRUCTURES[st].basis)*geometry(m,n,ax)['volume'])
                        self.assertLess(d['translation_error'],1e-8)
                        self.assertTrue(np.all((r>=0)&(r<H)))
                        sp,before,after=composition(d,mat)
                        self.assertEqual(before,after)
                        self.assertEqual(after,{e:v*len(r)//sum(ratio.values()) for e,v in ratio.items()})
    def test_bulk_coordination(self):
        for st,mat,_ in self.cases:
            for ax in PRESETS:
                a=MATERIALS[mat]; r,g,H,d=generate(1,0,a,3,3,3,0,structure=st,axis=ax)
                sp=np.array(composition(d,mat)[0]); tree=cKDTree(r,boxsize=H)
                self.assertAlmostEqual(d['min_after_A'],a*STRUCTURES[st].nearest_neighbor_ratio)
                for i,neigh in enumerate(tree.query_ball_point(r,a*STRUCTURES[st].nearest_neighbor_ratio+1e-7)):
                    count=len(neigh)-1
                    if st=='Perovskite': self.assertEqual(count,{'Sr':0,'Ti':6,'O':2}[sp[i]])
                    else: self.assertEqual(count,6 if st=='Rock salt' else 8)
                    self.assertTrue(all(sp[j]!=sp[i] for j in neigh if j!=i))
    def test_export(self):
        for st,mat,_ in self.cases:
            a=MATERIALS[mat]; r,g,H,d=generate(3,1,a,1,2,1,a*.4,structure=st)
            sp,before,after=composition(d,mat)
            self.assertEqual(sum(before.values())-sum(after.values()),d['removed'])
            with tempfile.TemporaryDirectory() as f:
                p=save_model(f,r,g,H,d,a,mat,'UNSET','UNSET'); tag=p.name.removeprefix('CONFIG.')
                xyz=(Path(f)/(tag+'.xyz')).read_text().splitlines()
                self.assertEqual([x.split()[0] for x in xyz[2:]],sp)
                np.testing.assert_allclose([[float(v) for v in x.split()[1:4]] for x in xyz[2:]],r,atol=1e-10)
                self.assertEqual([x.split()[3] for x in p.read_text().splitlines()[8:]],sp)
                self.assertEqual(json.loads((Path(f)/(tag+'.json')).read_text())['element_counts_after'],after)
    def test_custom(self):
        r,g,H,d=generate(1,0,4.,1,1,1,0,structure='Perovskite')
        self.assertEqual(composition(d,'Pb,Zr,O')[2],{'Pb':2,'Zr':2,'O':6})
if __name__=='__main__': unittest.main()
