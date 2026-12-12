"""Cubic [001]/[110]/[111] symmetric tilt bicrystal. Angstrom units; axis y, GB normal z.
Requires numpy, scipy, matplotlib. Run: python generate_gb.py --output results
"""
import argparse, math, json, re, csv
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from crystal_structures import STRUCTURES
from boundary_geometry import geometry, rotation110, rotation111, PRESETS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Crystal coordinates (u,v,w); w=[001]. Lab x,y,z: rotate in u,v plane,
# then map (u,v,w) -> (u,w,-v) to preserve handedness.
def rotation(m,n,sign):
    c,s=m/math.hypot(m,n),sign*n/math.hypot(m,n)
    return np.array([[c,-s,0],[0,0,1],[-s,-c,0]])

def generate(m,n,a=4.049,nx=2,ny=2,nz=3,cutoff=1.8,shift=(0.,0.),gap=0.,structure="FCC",axis="001"):
    if structure not in STRUCTURES:
        raise ValueError("Unknown crystal structure")
    crystal=STRUCTURES[structure]
    if not all(isinstance(v,(int,np.integer)) for v in (m,n,nx,ny,nz)):
        raise ValueError("m, n and repeat counts must be integers")
    geom=geometry(m,n,axis)
    if not (min(nx,ny,nz)>=1 and a>0 and gap>=0 and cutoff>=0):
        raise ValueError('Require positive sizes and a; nonnegative gap/cutoff')
    if not all(math.isfinite(v) for v in (a,cutoff,gap,*shift)):
        raise ValueError("All real parameters must be finite")
    if 2*len(crystal.basis)*nx*ny*nz*geom["volume"]>100000 or max(m,n)>100:
        raise ValueError("Model exceeds 100,000 atoms or max(m,n) > 100; reduce size")
    if cutoff >= a*crystal.nearest_neighbor_ratio:
        raise ValueError("Cutoff must be below bulk nearest-neighbor distance")
    px,py,pz=(a*v for v in geom["lengths"])
    if axis=="001": px=pz=a*math.hypot(m,n)  # preserve legacy floating-point order
    t=nz*pz; H=np.array([nx*px,ny*py,2*t+2*gap])
    # Cubic conventional-cell basis on an integer grid.
    # Enumerate a conservative cube around the inverse-rotated box.
    coords=[]; labels=[]; roles_all=[]; errors=[]; counts=[]
    for g,sign in enumerate((1,-1),1):
        R=rotation(m,n,sign) if axis=="001" else {"110":rotation110,"111":rotation111}[axis](m,n,sign)
        # Verify conventional-cell translations before gap.
        q=(R.T@np.diag([nx*px,ny*py,t]))/a
        qi=np.rint(q).astype(int)
        assert np.max(abs(q-qi))<1e-8
        errors.append(float(np.max(abs(q-qi))))
        bounds=np.array([nx*px,ny*py,t]); corners=np.array(np.meshgrid(*[(0,b) for b in bounds])).reshape(3,-1).T
        inv=corners@R*crystal.denominator/a; lo=np.floor(inv.min(axis=0)).astype(int)-2; hi=np.ceil(inv.max(axis=0)).astype(int)+2
        if math.prod(int(h-l+1) for l,h in zip(lo,hi))>4_000_000:
            raise ValueError("Candidate grid too large; reduce repeat counts or cell aspect ratio")
        k=np.array(np.meshgrid(*[np.arange(l,h+1) for l,h in zip(lo,hi)],indexing='ij')).reshape(3,-1).T
        k,roles=crystal.select_sites(k); r=k@R.T*a/crystal.denominator
        eps=1e-8; r[np.abs(r)<eps]=0
        mask=np.all((r>=0)&(r<bounds-eps),axis=1); r=r[mask]; roles=roles[mask]
        expected=len(crystal.basis)*nx*ny*nz*geom["volume"]; assert len(r)==expected,(len(r),expected)
        counts.append(len(r))
        if g==2: r[:,:2]=(r[:,:2]+shift)%H[:2]
        r[:,2]+=(g-1)*(t+gap)+gap/2
        coords.append(r); labels.extend([g]*len(r)); roles_all.extend(roles)
    r=np.vstack(coords)%H; g=np.array(labels); all_roles=np.asarray(roles_all)
    counts_before={str(k):int(np.count_nonzero(all_roles==k)) for k in np.unique(all_roles)}
    def min_dist(x): return float(cKDTree(x,boxsize=H).query(x,k=2)[0][:,1].min())
    before=min_dist(r); pairs=sorted(cKDTree(r,boxsize=H).query_pairs(cutoff)) if cutoff else []
    # Deterministic policy: retain grain 1, remove grain 2 in cross-grain conflicts.
    # Not an energy minimization; both interfaces are checked by periodic tree.
    remove={j if g[j]==2 else i for i,j in pairs if g[i]!=g[j]}
    keep=np.ones(len(r),bool); keep[list(remove)]=False; r,g=r[keep],g[keep]; roles=all_roles[keep]
    after=min_dist(r); assert not cutoff or not any(g[i]!=g[j] for i,j in cKDTree(r,boxsize=H).query_pairs(cutoff))
    sigma=geom["sigma"]
    info=dict(axis=axis,plane=list(geom["plane"]),structure=structure,basis_role_counts={str(k):int(np.count_nonzero(roles==k)) for k in np.unique(roles)},bulk_nn_A=a*crystal.nearest_neighbor_ratio,m=m,n=n,sigma=sigma,angle_deg=geom["angle_deg"],cell_A=H.tolist(),grain_counts_before=counts,removed=len(remove),atoms=len(r),min_before_A=before,min_after_A=after,translation_error=max(errors),cutoff_A=cutoff,gap_A=gap,shift_A=list(shift))
    info.update(site_roles=roles.tolist(),basis_role_counts_before=counts_before)
    return r,g,H,info

def write_config(path,r,g,H,a,element="Al",potential="EAM",arg="Mishin",species=None):
    if species is None:
        validate_material(element,potential,arg)
        species=[element]*len(r)
    if len(species)!=len(r): raise ValueError("Species count mismatch")
    if any(not re.fullmatch(r"[A-Z][a-z]?",e) for e in species): raise ValueError("Invalid element symbol")
    if not re.fullmatch(r"[A-Za-z0-9_.+-]+",potential) or not re.fullmatch(r"[A-Za-z0-9_.+-]+",arg): raise ValueError("Potential and ARG must be single tokens")
    header=species[0] if len(set(species))==1 else "M"
    # mdspass3 writeconfig.cpp: species, potential + ARG, N, alat,
    # three cell vectors divided by alat, fra, fractional xyz/species/group.
    with open(path,'w') as f:
        f.write(f'{header}\n{potential} {arg}\n{len(r)}\n{a:.12g}\n')
        for row in np.diag(H/a): f.write(' '.join(f'{v:.15e}' for v in row)+'\n')
        f.write('fra\n')
        for xyz,group,element in zip(r/H,g,species): f.write(' '.join(f'{v:.15e}' for v in xyz)+f' {element} {group}\n')
    lines=Path(path).read_text().splitlines(); assert int(lines[2])==len(lines)-8
    frac=np.array([[float(v) for v in line.split()[:3]] for line in lines[8:]])
    assert np.allclose(frac*H,r,atol=1e-10)

# Supported combinations checked against the bundled mdspass3 source.
MATERIALS = {"Al":4.049,"Cu":3.61,"Ni":3.52,"Au":4.08,"Ag":4.09,"Pd":3.89,"Pt":3.92,"Fe":2.866,"Mo":3.147,"Ta":3.301,"W":3.165}
EAM_ARGS = {"Mishin": ("Al","Cu","Ni","Au"), "GEAM": tuple(MATERIALS)}

STANDARD_ELEMENTS = {"FCC": ("Al","Cu","Ni","Au","Ag","Pd","Pt"),
                     "BCC": ("Fe","Mo","Ta","W"), "SC": (), "Diamond": ("Si","Ge","C"), "Zinc blende": ("SiC","GaAs","ZnS")}

# Presets are geometry only; they do not imply potential support.
COVALENT_MATERIALS={"Si":5.431,"Ge":5.658,"C":3.567,"SiC":4.36,"GaAs":5.653,"ZnS":5.409}
MATERIALS.update(COVALENT_MATERIALS)
STANDARD_ELEMENTS.update({'Rock salt': ('MgO','NaCl','CaO'), 'B2': ('NiAl','CsCl'), 'Perovskite': ('SrTiO3','BaTiO3','KTaO3')})
MATERIALS.update({'MgO':4.212,'NaCl':5.640,'CaO':4.81,'NiAl':2.887,'CsCl':4.123,'SrTiO3':3.905,'BaTiO3':4.00,'KTaO3':3.989})
NEW_STRUCTURES=("Diamond","Zinc blende","Rock salt","B2","Perovskite")
DEFAULT_MATERIAL = {k: v[0] if v else 'Al' for k,v in STANDARD_ELEMENTS.items()}
COMPOUNDS={"SiC":("Si","C"),"GaAs":("Ga","As"),"ZnS":("Zn","S"), "MgO":("Mg","O"), "NaCl":("Na","Cl"), "CaO":("Ca","O"), "NiAl":("Ni","Al"), "CsCl":("Cs","Cl"), "SrTiO3":("Sr","Ti","O"), "BaTiO3":("Ba","Ti","O"), "KTaO3":("K","Ta","O")}
def role_mapping(structure, material):
    roles=sorted({row[0] for row in STRUCTURES[structure].basis})
    elements=COMPOUNDS.get(material,tuple(x.strip() for x in material.split(',')))
    if len(elements)!=len(roles) or any(not re.fullmatch(r"[A-Z][a-z]?",e) for e in elements):
        raise ValueError(f"Specify one element per site role ({', '.join(roles)}), separated by a comma.")
    return dict(zip(roles,elements))

def composition(info,material):
    mapping=role_mapping(info['structure'],material)
    species=[mapping[k] for k in info['site_roles']]
    def counts(roles):
        out={e:0 for e in mapping.values()}
        for k,v in roles.items(): out[mapping[k]]+=v
        return out
    return species,counts(info['basis_role_counts_before']),counts(info['basis_role_counts'])

def material_warning(structure, element):
    notes = []
    if element not in STANDARD_ELEMENTS[structure]:
        notes.append("Non-standard structure; check stability.")
    return " ".join(notes)

def validate_material(element,potential,arg):
    if potential != "EAM" or arg not in EAM_ARGS or element not in EAM_ARGS[arg]:
        raise ValueError("Unsupported material/potential combination. Use EAM Mishin or GEAM for the listed metals.")

def model_tag(info,element,arg):
    axis_tag="" if info.get("axis","001")=="001" else "_axis"+info["axis"]
    return f"{info.get('structure','FCC').replace(' ','_')}_{element.replace(',','-').replace(' ','')}_{arg}{axis_tag}_m{info['m']}_n{info['n']}"

def save_model(out,r,g,H,info,a,element,potential,arg):
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    tag=model_tag(info,element,arg)
    species,before,after=composition(info,element)
    write_config(out/f'CONFIG.{tag}',r,g,H,a,element,potential,arg,species=species)
    with (out/f'{tag}.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['x_A','y_A','z_A','grain','species','site_role'])
        w.writerows((*xyz,int(grain),el,role) for xyz,grain,el,role in zip(r,g,species,info['site_roles']))
    with (out/f'{tag}.xyz').open('w') as f:
        lattice=' '.join(str(x) for x in np.diag(H).ravel())
        f.write(f'{len(r)}\nLattice="{lattice}" Properties=species:S:1:pos:R:3:grain:I:1:site_role:S:1 pbc="T T T"\n')
        for xyz,grain,el,role in zip(r,g,species,info['site_roles']):
            f.write(f'{el} '+ ' '.join(f'{x:.15g}' for x in xyz)+f' {grain} {role}\n')
    fig,ax=plt.subplots(figsize=(5,7)); plot_model(ax,r,g,H,info,a); fig.tight_layout(); fig.savefig(out/f'{tag}.png',dpi=160); plt.close(fig)
    data=dict(info,element=element,potential=potential,arg=arg,a_A=a,element_counts_before=before,element_counts_after=after,role_mapping=role_mapping(info['structure'],element))
    data.pop("site_roles",None)
    (out/f'{tag}.json').write_text(json.dumps(data,indent=2))
    return out/f'CONFIG.{tag}'

def plot_model(ax,r,g,H,info,a):
    ax.clear()
    # Full projection along the common rotation axis (lab y).
    roles=np.asarray(info.get('site_roles',['A']*len(r)))
    multi_role = len(set(roles)) > 1
    for k,col in [(1,'#3575a5'),(2,'#d38a43')]:
        for role,marker in [('A','o'),('B','x'),('O','^')]:
            sel=(g==k)&(roles==role)
            if np.any(sel): ax.scatter(r[sel,0],r[sel,2],s=12,c=col,marker=marker,label=f'Grain {k} / {role}' if multi_role else f'Grain {k}',alpha=.75)
    for z in [0,H[2]/2,H[2]]: ax.axhline(z,ls='--',color='gray',lw=.8)
    ax.set(xlim=(0,H[0]),ylim=(0,H[2]),aspect='equal',xlabel='x (Å)',ylabel='z (Å)',title=f"{info.get('structure','FCC')} [{info.get('axis','001')}] Sigma {info['sigma']}, ({ ' '.join(map(str,info['plane'])) }), {info['angle_deg']:.2f}°")
    ax.legend(loc='upper right',fontsize=8)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--axis',choices=PRESETS,default='001'); ap.add_argument('--structure',choices=STRUCTURES,default='FCC'); ap.add_argument('--output',default='results'); ap.add_argument('--element',default=None,help='Element, material preset or comma-separated role elements'); ap.add_argument('--potential',default=None); ap.add_argument('--arg',default=None); ap.add_argument('--a',type=float); ap.add_argument('--cutoff',type=float,default=None); ap.add_argument('--m',type=int); ap.add_argument('--n',type=int)
    for name,default in [('nx',2),('ny',2),('nz',3)]: ap.add_argument('--'+name,type=int,default=default)
    for name in ['shift-x','shift-y','gap']: ap.add_argument('--'+name,type=float,default=0.)
    args=ap.parse_args(); args.element=args.element or DEFAULT_MATERIAL[args.structure]
    role_mapping(args.structure,args.element)
    if args.a is None and args.element not in MATERIALS: ap.error('Custom material requires --a')
    a=args.a if args.a is not None else MATERIALS[args.element]
    if args.cutoff is None: args.cutoff=0. if args.structure in NEW_STRUCTURES else 1.8
    if (args.m is None)!=(args.n is None): ap.error('specify both m and n')
    args.potential=args.potential or ('UNSET' if args.structure in NEW_STRUCTURES else 'EAM')
    args.arg=args.arg or ('UNSET' if args.potential!='EAM' else ('Mishin' if args.element in EAM_ARGS['Mishin'] else 'GEAM'))
    warning=material_warning(args.structure,args.element)
    if warning: print("WARNING: "+warning)
    cases=PRESETS[args.axis][:4] if args.m is None else [(args.m,args.n)]
    for m,n in cases:
        r,g,H,info=generate(m,n,a,args.nx,args.ny,args.nz,args.cutoff,(args.shift_x,args.shift_y),args.gap,args.structure,args.axis)
        print(save_model(args.output,r,g,H,info,a,args.element,args.potential,args.arg)); print(json.dumps({k:v for k,v in info.items() if k!="site_roles"},indent=2))
if __name__=='__main__': main()
