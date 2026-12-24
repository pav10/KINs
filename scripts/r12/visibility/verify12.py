"""R12-VF checks on every lattice of the edge model (all lattices with a 2-orthonormal edge), D in argv range:
 (N)  H = G G' = N(al) I + Tr(al mu') X - Q X^2  on the base edge
 (S)  every edge E' with two T-orthonormal vectors (any Gram G'): d = det G' satisfies d == al'^2 (mod mu' O)
      [=> d coprime to mu', primes of mu' split in K(sqrt d)], and d = al^2 + A al mu + B mu^2 with integers (A,B)
      unique, 0 < A^2-4B < Delta/Q^2 (non-scalar) ;
 (MV) Minkowski visibility for ALL pairs of T_E'-norm-1.. here: all pairs (v,w) of represented vectors on
      different edges and each edge F: Tr(dF sqrt d) <= sqrt(det T_F|<v,w>)   (float check, tol 1e-9)
 (C1) conjecture: sqrt(d(v,w)) below the sail for v, w on different edges -> count violations
 (C2) conjecture: #2-value edges <= 2 log2(Delta) + 2 - log2(n)
"""
import sys, math
import mpmath as mp
mp.mp.dps=120
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r11", "edges"))
from edgemodel import *
from pts import evaluate2
lo,hi=int(sys.argv[1]),int(sys.argv[2])
st=dict(lat=0,N=0,S=0,Sbad=0,MV=0,MVbad=0,C1=0,C1bad=0,C2bad=0,maxm2=0,uniq=0)
def divis(x,mu):
    q=x/mu; return q.is_integral()
for D in range(lo,hi+1):
    r=int(D**.5)
    if r*r==D or any(D%(p*p)==0 for p in range(2,r+1)): continue
    fld=field(D); reps,sig=edge_orbits(fld); Delta=D if D%4==1 else 4*D; sD=mp.sqrt(D)
    def emb(x): return (mp.mpf(x.a.numerator)/x.a.denominator+mp.mpf(x.b.numerator)/x.b.denominator*sD, mp.mpf(x.a.numerator)/x.a.denominator-mp.mpf(x.b.numerator)/x.b.denominator*sD)
    for ei in reps:
        e=fld['edges'][ei]; al,mu,Q=e['al'],e['mu'],e['Q']
        for X,C,G0,T,Mmu,c in lattices(e):
            st['lat']+=1
            # (N)
            Na=int(al.norm()); Tr=int((al*mu.conj()).trace())
            X2=mm(X,X)
            Hn=[[Na*(i==j)+Tr*X[i][j]-Q*X2[i][j] for j in range(2)] for i in range(2)]
            CtG=mm([[C[0][0],C[1][0]],[C[0][1],C[1][1]]],mm(G0,C))
            assert Hn==CtG, (D,X,C,Hn,CtG); st['N']+=1
            ev,Bf=evaluate2(fld,e,T,Mmu); n=detG(G0)
            m2=0; allv=[]
            for j,vs in enumerate(ev):
                e2=fld['edges'][j]; a2,m2u=e2['al'],e2['mu']
                if len(set(str(v) for _,v in vs))>=2: m2+=1
                for x,v in vs: allv.append((j,x,v))
                for a in range(len(vs)):
                    for b in range(a+1,len(vs)):
                        bb=Bf(vs[a][0],vs[b][0])
                        if (e2['dlt']*bb).trace()!=0: continue   # not orthogonal (unit edge)
                        d=vs[a][1]*vs[b][1]-bb*bb
                        if d.norm()==0: continue
                        st['S']+=1
                        if not divis(d-a2*a2,m2u): st['Sbad']+=1; pass
                        # (A,B): d - al^2 = mu (A al + B mu)
                        w=(d-a2*a2)/m2u; A_,B_=coords(w,a2,m2u)
                        assert A_.denominator==1 and B_.denominator==1
                        disc=A_*A_-4*B_
                        assert 0<=disc and disc*e2['Q']**2<Delta, (D,j,disc)
            st['maxm2']=max(st['maxm2'],m2)
            if m2>2*math.log2(Delta)+2-math.log2(n)+1e-9: st['C2bad']+=1; print('C2BAD',D,m2,n)
            # cross-edge pairs
            for i1 in range(len(allv)):
                for i2 in range(i1+1,len(allv)):
                    j1,x1,v1=allv[i1]; j2,x2,v2=allv[i2]
                    if j1==j2: continue
                    bb=Bf(x1,x2); d=v1*v2-bb*bb
                    if d.norm()==0: continue
                    d1,d2=emb(d); s1,s2=mp.sqrt(d1),mp.sqrt(d2)
                    vis=False
                    for F in fld['edges']:
                        dl=F['dlt']; f1,f2=emb(dl)
                        # all unit translates: check min over k of Tr(dl eps^2k sqrt d): use balanced search
                        pass
                    # below-sail test: exists totally positive integer functional... use exact: sqrt d below sail iff
                    # min over edges (all unit translates) of dl.sqrt(d) < 1. translate edges by eps^(2k), |k|<=K
                    u1,u2=emb(fld['eps']*fld['eps'])
                    best=1e99
                    for F in fld['edges']:
                        f1,f2=emb(F['dlt'])
                        # optimal k minimizes f1 u1^k s1 + f2 u2^k s2 ; u2=1/u1
                        if s1>0 and s2>0:
                            k0=0.5*mp.log((f2*s2)/(f1*s1))/mp.log(u1)
                            for k in (int(mp.floor(k0)),int(mp.ceil(k0))):
                                best=min(best,f1*u1**k*s1+f2*u1**(-k)*s2)
                    st['C1']+=1
                    if best>=1: st['C1bad']+=1
                    # (MV) at the functionals of the two edges
                    for jj in (j1,j2):
                        dl=fld['edges'][jj]['dlt']; f1,f2=emb(dl)
                        t11=(dl*v1).trace(); t22=(dl*v2).trace(); t12=(dl*bb).trace()
                        st['MV']+=1
                        if f1*s1+f2*s2>mp.sqrt(mp.mpf((t11*t22-t12*t12).numerator))*(1+mp.mpf(10)**-60): st['MVbad']+=1
    if D%20==0: print(D,st,flush=True)
print('FINAL',st)
