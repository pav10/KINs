import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Exact check (repo edge model, scripts/r11/edges/edgemodel.py) of the two-halves / plane statements on real fields of a
fixed odd shape P: for every maximal lattice with a two-value edge, record values per edge; report max s_sq, and the
number of left / right classes."""
import sys, os, json, time
R=_R
for p in ('scripts/r11/edges','src','scripts/r14/frames'): sys.path.insert(0, os.path.join(R,p))
import edgemodel as em
from rqf import same_square_class
from gen import sail, matP, G2
from sympy import factorint
def classes(vals):
    reps=[]
    for v in vals:
        if not any(same_square_class(v,r) for r in reps): reps.append(v)
    return reps
def run(P,k):
    A=matP(P); h,g,h2=A[0][0],A[0][1],A[1][1]
    t0=(-h2*pow(g,-1,h))%h
    t=t0+k*h
    num=(h*t+2*g)**2+4; assert num%(h*h)==0; D=num//(h*h)
    fac=factorint(D); sq=all(e==1 for e in fac.values())
    if not sq or D%4!=1: return dict(P=P,k=k,D=D,skip=True)
    fld=em.field(D); s=fld["s"]; n=len(P); c=n//2
    reps,sig=em.edge_orbits(fld)
    us=[e['u'] for e in fld['edges']]
    fixed=[j for j in range(s) if sig[j]==j]
    res=dict(P=P,k=k,t=t,D=D,sqfree=sq,s=s,u=us,unit=fixed)
    best=0; worst_both=0; nl=0
    for ei in reps:
        e=fld['edges'][ei]
        for X,C,G0,T,Mmu,cc in em.lattices(e):
            ev=em.evaluate(fld,e,T,Mmu); nl+=1
            allv=[v for _,vs in ev for v in vs]
            ncl=len(classes(allv)); best=max(best,ncl)
            uc=fixed[0]
            L=[v for j,(_,vs) in enumerate(ev) if j<uc for v in vs]
            Rr=[v for j,(_,vs) in enumerate(ev) if j>uc for v in vs]
            cl,cr=len(classes(L)),len(classes(Rr))
            if min(cl,cr)>worst_both: worst_both=min(cl,cr); res['both_example']=dict(edge=ei,X=X,k=[kk for kk,_ in ev],G0=G0)
    res.update(S2=best,min_LR_max=worst_both,nlat=nl)
    S,b,_=G2(P,KU=0); res['G2']=b[0]; res['c']=S['c']
    return res
if __name__=='__main__':
    P=eval(sys.argv[1])
    for k in map(int,sys.argv[2:]):
        t=time.time(); r=run(P,k); r['sec']=round(time.time()-t,1); print(json.dumps(r),flush=True)
