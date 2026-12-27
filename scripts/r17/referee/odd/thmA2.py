import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""Referee test of Thm A / Thm B / 4.2 on real fields via the repo edge model (read-only import).
For every lattice of the edge model generated from a LEFT rep edge (frame on a left edge), record:
 - degenerate? (edge 0 and det X = 0)
 - number of right values and right classes
 - left values not in the frame's rational plane Z-lattice values (Thm B), up to eta^m."""
import sys, os, json, time
R=_R
for p in ('scripts/r11/edges','src'): sys.path.insert(0, os.path.join(R,p))
import edgemodel as em
from rqf import QF, same_square_class
from sympy import factorint
from math import isqrt
from fractions import Fraction as F

def matP(P):
    A=[[1,0],[0,1]]
    for p in P: A=[[A[0][0]*p+A[0][1],A[0][0]],[A[1][0]*p+A[1][1],A[1][0]]]
    return A
def classes(vals):
    reps=[]
    for v in vals:
        if not any(same_square_class(v,r) for r in reps): reps.append(v)
    return reps
def sos_ok(n,m,X):
    x1,a,x2=X
    p=0
    while p*p<=n:
        r=n-p*p; q=isqrt(r)
        if q*q==r:
            for sq in (q,-q):
                if x1*p*p+2*a*p*sq+x2*sq*sq==m: return True
        p+=1
    return False
def in_plane(v,al,mu,X,usq):
    for k in range(-3,4):
        w=v
        if k>0:
            for _ in range(k): w=w*usq
        elif k<0:
            inv=usq.conj()
            for _ in range(-k): w=w*inv
        n,m=em.coords(w,al,mu)
        if n.denominator==1 and m.denominator==1 and 0<n<=10**5 and sos_ok(int(n),int(m),X): return True
    return False

def evaluate2(fld, e, T, Mmu, uc):
    TM = em.mm(T, Mmu)
    al, mu, t1, t2 = e['al'], e['mu'], e['t1'], e['t2']
    out = []
    for j,e2 in enumerate(fld['edges']):
        if j==uc: out.append((0,[])); continue
        lam = e2['dlt']/e['dlt']
        a, b = em.coords(lam, QF(al.D,1,0), fld['th'])
        Tp = [[int(a*T[i][jj]+b*TM[i][jj]) for jj in range(4)] for i in range(4)]
        sv = em.norm1(Tp)
        vals = []
        for x in sv:
            y0 = sum(x[i]*T[i][jj]*x[jj] for i in range(4) for jj in range(4))
            m1 = sum(x[i]*TM[i][jj]*x[jj] for i in range(4) for jj in range(4))
            y1 = F(m1 - y0*t1, t2)
            v = y0*al + y1*mu
            if v not in vals: vals.append(v)
        out.append((len(sv), vals))
    return out

def run(P,k):
    A=matP(P); h,g,h2=A[0][0],A[0][1],A[1][1]
    t0=next(t for t in range(h) if (t*g+h2)%h==0); t=t0+k*h
    num=(h*t+2*g)**2+4
    if num%(h*h): return None
    D=num//(h*h)
    if D%4!=1 or any(e>1 for e in factorint(D).values()): return dict(t=t,D=D,skip=True)
    fld=em.field(D); s=fld['s']
    reps,sig=em.edge_orbits(fld)
    fixed=[j for j in range(s) if sig[j]==j]; uc=fixed[0]
    us=[e['u'] for e in fld['edges']]
    usq=fld['eps']*fld['eps']
    out=dict(P=P,t=t,D=D,s=s,u=us,uc=uc,nlat=0,nondeg_with_right=0,deg_right_classes_max=0,thmB_viol=0,max_left_cls=0,max_s=0,ex=[])
    for ei in reps:
        if ei>=uc: continue
        e=fld['edges'][ei]
        for X,C,G0,T,Mmu,c in em.lattices(e):
            ev=evaluate2(fld,e,T,Mmu,uc); out['nlat']+=1
            Xt=(X[0][0],X[0][1],X[1][1])
            deg=(ei==0 and X[0][0]*X[1][1]-X[0][1]**2==0)
            Lv=[v for j,(_,vs) in enumerate(ev) if j<uc for v in vs]
            Rv=[v for j,(_,vs) in enumerate(ev) if j>uc for v in vs]
            Uv=[v for j,(_,vs) in enumerate(ev) if j==uc for v in vs]
            lc=len(classes(Lv)); rc=len(classes(Rv)); tot=len(classes(Lv+Rv+Uv))
            out['max_left_cls']=max(out['max_left_cls'],lc); out['max_s']=max(out['max_s'],tot)
            scalar=(Xt[0]==Xt[2] and Xt[1]==0)
            if not deg and not scalar and Rv:
                out['nondeg_with_right']+=1
                if len(out['ex'])<3: out['ex'].append(dict(edge=ei,X=Xt,C=C,k=[kk for kk,_ in ev],rc=rc))
            if deg: out['deg_right_classes_max']=max(out['deg_right_classes_max'],rc)
            bad=[v for v in Lv if not in_plane(v,e['al'],e['mu'],Xt,usq)]
            if bad: out['thmB_viol']+=1
    return out
if __name__=='__main__':
    P=eval(sys.argv[1])
    for k in map(int,sys.argv[2:]):
        t0=time.time(); r=run(P,k)
        if r is None: continue
        r['sec']=round(time.time()-t0,1); print(json.dumps(r,default=str),flush=True)
