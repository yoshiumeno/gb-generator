"""Conventional-cell commensurate rectangular symmetric tilt geometries."""
import math
import numpy as np

PRESETS = {'001': [(3,1),(2,1),(5,1),(3,2),(4,1),(7,1),(5,2),(6,1),(1,0),(1,1)],
           '110': [(1,1),(2,1),(3,1),(1,2),(4,1),(3,2),(5,1),(1,0),(0,1)],
           '111': [(3,1),(2,1),(4,1),(5,1),(5,2),(7,2),(1,0),(1,1),(0,1)]}

def geometry(m,n,axis='001'):
    if axis not in PRESETS or not all(isinstance(v,(int,np.integer)) for v in (m,n)) or min(m,n)<0 or math.gcd(m,n)!=1 or (axis=='001' and m<n):
        raise ValueError('Use coprime nonnegative m,n; for [001], m >= n.')
    factor={'001':1,'110':2,'111':3}[axis]
    d=m*m+factor*n*n
    sigma=d
    while sigma%2==0: sigma//=2
    angle=2*math.degrees(math.atan2(n*math.sqrt(factor),m))
    plane=(m,n,0) if axis=='001' else (n,n,m)
    lengths=(math.sqrt(d),1.,math.sqrt(d)) if axis=='001' else (math.sqrt(2*d),math.sqrt(2),math.sqrt(d))
    if axis=='111':
        plane=(m+n,-m+n,-2*n)
        divisor=math.gcd(*plane)
        plane=tuple(v//divisor for v in plane)
        lengths=(math.sqrt(6*d),math.sqrt(3),math.sqrt(2*d))
    return dict(sigma=sigma,angle_deg=angle,plane=plane,lengths=lengths,volume=d*{'001':1,'110':2,'111':6}[axis])

def rotation110(m,n,sign):
    d=m*m+2*n*n
    return np.array([[-m,-m,2*sign*n],[1,-1,0],[sign*n,sign*n,m]],dtype=float)/np.array([[math.sqrt(2*d)],[math.sqrt(2)],[math.sqrt(d)]])

def rotation111(m,n,sign):
    # f=[1,-1,0], e=[1,1,-2], y=[1,1,1].
    # Whole conventional-cell translations along all three lab axes.
    z=np.array([m+sign*n,-m+sign*n,-2*sign*n],dtype=float)
    y=np.array([1.,1.,1.])
    x=np.cross(y,z)
    return np.array([v/np.linalg.norm(v) for v in (x,y,z)])

def title(m,n,axis='001'):
    g=geometry(m,n,axis); p=' '.join(map(str,g['plane']))
    return f"Sigma {g['sigma']} ({p}) — {g['angle_deg']:.2f}°"
