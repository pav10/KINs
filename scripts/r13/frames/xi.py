import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""For every model lattice: frame points Xi_E = mu_E' * sqrt(d_E/d0) over all two-value edges (all frames with distinct values)."""
import sys,json,math,time
sys.path.insert(0,_HERE)
from edgemodel import *
from pts import evaluate2
def sgn(x):
    if x.a<0 or (x.a==0 and x.b<0): return -x
    return x
def lat_xi(fld,e,X,T,Mmu):
    ev,Bf=evaluate2(fld,e,T,Mmu)
    al,mu=e['al'],e['mu']
    d0=(al+X[0][0]*mu)*(al+X[1][1]*mu)-X[0][1]**2*mu*mu
    out=[]
    for j,vs in enumerate(ev):
        e2=fld['edges'][j]
        for a in range(len(vs)):
            for b in range(a+1,len(vs)):
                if vs[a][1]!=vs[b][1]:
                    bb=Bf(vs[a][0],vs[b][0]); d=vs[a][1]*vs[b][1]-bb*bb
                    xi=(d/d0).sqrt_in_K(); assert xi is not None
                    Xi=sgn(e2['mu'].conj()*xi)
                    out.append((j,e2['Q'],Xi,d))
    return out,d0,ev
def run(D,keep=3):
    fld=field(D); reps,sig=edge_orbits(fld)
    mx=0;mxm2=0;hist={};best=[]
    for ei in reps:
        e=fld['edges'][ei]
        for X,C,G0,T,Mmu,c in lattices(e):
            out,d0,ev=lat_xi(fld,e,X,T,Mmu)
            m2=len(set(j for j,_,_,_ in out)); nx=len(set(x for _,_,x,_ in out))
            nN=len(set(abs(x.norm()) for _,_,x,_ in out))
            hist[(m2,nx)]=hist.get((m2,nx),0)+1
            if (nx,m2)>(mx,mxm2) or m2>=max(mxm2,4):
                best.append(dict(m2=m2,nx=nx,nN=nN,n=detG(G0),d0=str(d0),pts=[(j,Q,str(x),str(x.norm())) for j,Q,x,_ in out]))
            mx=max(mx,nx);mxm2=max(mxm2,m2)
    best.sort(key=lambda b:(-b['nx'],-b['m2'])); b1=best[:keep]
    best.sort(key=lambda b:(-b['m2'],-b['nx'])); b1+=best[:keep]
    return dict(D=D,s=fld['s'],maxnx=mx,maxm2=mxm2,hist=sorted((k[0],k[1],v) for k,v in hist.items()),best=b1)
if __name__=='__main__':
    out=sys.argv[1]
    for D in map(int,sys.argv[2:]):
        t=time.time(); r=run(D); r['sec']=round(time.time()-t,1)
        open(out,'a').write(json.dumps(r)+'\n')
        print(D,r['s'],'maxnx',r['maxnx'],'maxm2',r['maxm2'],r['hist'],r['sec'],flush=True)
