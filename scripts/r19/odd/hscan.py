import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Test of Theorem H on real fields (edge model, read-only import of the repo + R17 referee thmA2 helpers).
For each lattice of the edge model generated from a frame on a LEFT edge: lc = #left classes, rc = #right classes.
Theorem H predicts lattices with lc>=2 and rc>=2 only for t in a thin set (Pell / quadratic progression / finite).
Records per t: number of such lattices, how many are unimodular (det G0 = 1), degenerate flag."""
import sys, os, json, time
R=(_R + '')
for p in ('scripts/r11/edges','src','scripts/r17/referee/odd'): sys.path.insert(0, os.path.join(R,p))
import edgemodel as em
from thmA2 import matP, classes, evaluate2
from sympy import factorint
def run(P,k):
    A=matP(P); h,g,h2=A[0][0],A[0][1],A[1][1]
    t0=next(t for t in range(h) if (t*g+h2)%h==0); t=t0+k*h
    num=(h*t+2*g)**2+4
    if num%(h*h): return None
    D=num//(h*h)
    if D%4!=1 or any(e>1 for e in factorint(D).values()): return None
    fld=em.field(D); s=fld['s']
    if s!=len(P)+1: return dict(t=t,D=D,bad_s=s)
    reps,sig=em.edge_orbits(fld)
    uc=[j for j in range(s) if sig[j]==j][0]
    out=dict(P=P,k=k,t=t,D=D,nlat=0,both=0,both_uni=0,both_deg=0,max_tot=0,ex=[])
    for ei in reps:
        if ei>=uc: continue
        e=fld['edges'][ei]
        for X,C,G0,T,Mmu,c in em.lattices(e):
            ev=evaluate2(fld,e,T,Mmu,uc); out['nlat']+=1
            Lv=[v for j,(_,vs) in enumerate(ev) if j<uc for v in vs]
            Rv=[v for j,(_,vs) in enumerate(ev) if j>uc for v in vs]
            Uv=[v for j,(_,vs) in enumerate(ev) if j==uc for v in vs]
            lc=len(classes(Lv)); rc=len(classes(Rv))
            tot=len(classes(Lv+Rv+Uv)); out['max_tot']=max(out['max_tot'],tot)
            if lc>=2 and rc>=2:
                uni=(G0[0][0]*G0[1][1]-G0[0][1]**2==1)
                deg=(ei==0 and X[0][0]*X[1][1]-X[0][1]**2==0)
                out['both']+=1; out['both_uni']+=uni; out['both_deg']+=deg
                if len(out['ex'])<2: out['ex'].append(dict(edge=ei,X=X,C=C,G0=G0,lc=lc,rc=rc,tot=tot,uni=uni))
    return out
if __name__=='__main__':
    P=eval(sys.argv[1]); K=int(sys.argv[2]); tl=float(sys.argv[3])
    t00=time.time()
    for k in range(1,K+1):
        if time.time()-t00>tl: print('# time limit at k',k); break
        r=run(P,k)
        if r: print(json.dumps(r),flush=True)
