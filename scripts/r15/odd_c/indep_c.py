"""Independent certificate (no repo code): frame lattices G = alpha_1 I + c mu_1 S on runs (a=bc^2,b)^r.
Own Q(sqrt D) arithmetic, own sail, own square test, own CF period; PARI only for factorisation + proven primality.
Usage: indep_c.py file.jsonl [odd]   (records with b,c,U,r,t,X; for 'odd' records with P,t,j0,X)"""
import sys, json
from fractions import Fraction as F
from math import isqrt
class E:
    __slots__=('A','B','D')
    def __init__(s,A,B,D): s.A=F(A); s.B=F(B); s.D=D
    def __add__(s,o): o=o if isinstance(o,E) else E(o,0,s.D); return E(s.A+o.A,s.B+o.B,s.D)
    __radd__=__add__
    def __sub__(s,o): o=o if isinstance(o,E) else E(o,0,s.D); return E(s.A-o.A,s.B-o.B,s.D)
    def __mul__(s,o):
        if not isinstance(o,E): return E(s.A*o,s.B*o,s.D)
        return E(s.A*o.A+s.D*s.B*o.B, s.A*o.B+s.B*o.A, s.D)
    __rmul__=__mul__
    def conj(s): return E(s.A,-s.B,s.D)
    def norm(s): return s.A*s.A-s.D*s.B*s.B
    def tr(s): return 2*s.A
    def inv(s): n=s.norm(); return E(s.A/n,-s.B/n,s.D)
    def __truediv__(s,o): return s*o.inv()
    def __eq__(s,o): return s.A==o.A and s.B==o.B
    def totpos(s):
        # A + B sqrt D > 0 and A - B sqrt D > 0
        return s.A>0 and s.norm()>0
def issq(q):
    q=F(q); return q>=0 and isqrt(q.numerator)**2==q.numerator and isqrt(q.denominator)**2==q.denominator
def rsqrt(q): q=F(q); return F(isqrt(q.numerator),isqrt(q.denominator))
def is_square(w):
    if w.B==0: return issq(w.A) or issq(w.A/w.D)
    N=w.norm()
    if not issq(N): return False
    n=rsqrt(N)
    for sg in (n,-n):
        c2=(w.A+sg)/2
        if c2>0 and issq(c2):
            c=rsqrt(c2); d=w.B/(2*c)
            if c*c+w.D*d*d==w.A: return True
    return False
def contmat(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def field(P,t):
    h,g,g2,h2=contmat(P); assert g==g2
    assert (t*g+h2)%h==0; n0=(t*g+h2)//h
    if t%2: D=t*t+4*n0; y=E(F(t,2),F(1,2),D)
    else: D=t*t//4+n0; y=E(t//2,1,D)
    return D,y,n0
def cf_period(D):
    if D%4==1: P,Q=1,2
    else: P,Q=0,1
    r=isqrt(D); a0=(P+r)//Q; P=a0*Q-P; Q=(D-P*P)//Q; P1,Q1=P,Q; out=[]
    while True:
        a=(P+r)//Q; out.append(a); P=a*Q-P; Q=(D-P*P)//Q
        if (P,Q)==(P1,Q1): return out
def sqfree_proven(D):
    import cypari2; pari=cypari2.Pari()
    fa=pari.factor(D)
    for k in range(len(fa[0])):
        p=int(fa[0][k]); e=int(fa[1][k])
        if e>1: return False
        assert pari.isprime(p)   # PARI isprime: proven (APRCL/ECPP)
    return True
def sail(P,t,y,N):
    seq=[]; 
    while len(seq)<N+2: seq+=list(P)+[t]
    b=[E(1,0,y.D),y]
    for i in range(1,N+1): b.append(b[-1]*seq[i-1]+b[-2])
    return lambda i: b[i+1]
def mv(M,v): return [M[0][0]*v[0]+M[0][1]*v[1], M[1][0]*v[0]+M[1][1]*v[1]]
def Qv(G,v): return G[0][0]*v[0]*v[0]+G[0][1]*v[0]*v[1]*2+G[1][1]*v[1]*v[1]
def certify(P,t,j0,X,Sstep,nsteps_back,nsteps_fwd,want_s,unimod_expected):
    """frame Gram alpha_{j0} I + mu_{j0} X; levels j0-nsteps_back .. j0+nsteps_fwd via Sstep (integral, det -1)."""
    D,y,n0=field(P,t)
    n=len(P); beta=sail(P,t,y,4*n+8)
    al=lambda j: beta(2*j-1); mu=lambda j: beta(2*j)
    G=[[al(j0)+mu(j0)*X[0][0], mu(j0)*X[0][1]],[mu(j0)*X[1][0], al(j0)+mu(j0)*X[1][1]]]
    for row in G:
        for e in row: assert (e.A.denominator*e.B.denominator) in (1,2,4)
    det=G[0][0]*G[1][1]-G[0][1]*G[1][0]
    assert G[0][0].totpos() and det.totpos()
    sdet=Sstep[0][0]*Sstep[1][1]-Sstep[0][1]*Sstep[1][0]; assert abs(sdet)==1
    Sinv=[[Sstep[1][1]*sdet,-Sstep[0][1]*sdet],[-Sstep[1][0]*sdet,Sstep[0][0]*sdet]]
    base=[[1,0],[0,1]]; lev={j0:base}
    for k in range(1,nsteps_back+1): lev[j0-k]=[mv(Sinv,v) for v in lev[j0-k+1]]
    for k in range(1,nsteps_fwd+1): lev[j0+k]=[mv(Sstep,v) for v in lev[j0+k-1]]
    yp=y.conj(); vals=[]
    for j in sorted(lev):
        dl=(E(0,0,D)-mu(j).conj())/(y-yp)
        assert dl.totpos()
        for v in lev[j]:
            vv=[E(v[0],0,D),E(v[1],0,D)]
            x=Qv(G,vv); assert x.totpos() and dl*x.tr() is not None
            assert (dl*x).tr()==1, ("trace",j)
            vals.append((j,x))
    eps=beta(n) if (n%2==1) else beta(2*n+1)
    unimod = (det==eps)
    assert unimod==unimod_expected, (unimod, det.norm())
    if unimod and n%2==1:
        Pm=[[0,1],[-1,0]]
        adj=[[G[1][1],G[0][1]*(-1)],[G[1][0]*(-1),G[0][0]]]
        S=[[adj[0][0]*Pm[0][0]+adj[0][1]*Pm[1][0], adj[0][0]*Pm[0][1]+adj[0][1]*Pm[1][1]],
           [adj[1][0]*Pm[0][0]+adj[1][1]*Pm[1][0], adj[1][0]*Pm[0][1]+adj[1][1]*Pm[1][1]]]
        for (j,x) in list(vals):
            pass
        for j in sorted(lev):
            dl=(E(0,0,D)-mu(j).conj())/(y-yp)/eps
            for v in lev[j]:
                vv=[E(v[0],0,D),E(v[1],0,D)]
                w=mv(S,vv); x=Qv(G,w); assert x==eps*Qv(G,vv)
                assert (dl*x).tr()==1 and x.totpos()
                vals.append((('eps',j),x))
    reps=[]
    for (_,x) in vals:
        if not any(is_square(x*c) for c in reps): reps.append(x)
    cf=cf_period(D)
    return dict(D=D,s=len(cf),s_ok=(len(cf)==want_s),cf_ok=(cf[:-1]==list(P) and cf[-1]==t if D%4==1 else cf[:-1]==list(P)),
                unimod=unimod,values=len(vals),distinct=len(set((x.A,x.B) for _,x in vals)),classes=len(reps))
if __name__=='__main__':
    fn=sys.argv[1]; mode=sys.argv[2] if len(sys.argv)>2 else 'c'
    for line in open(fn):
        R=json.loads(line)
        if mode=='c':
            b,c,U,r,t=R['b'],R['c'],R['U'],R['r'],R['t']; a=b*c*c
            P=[U,b]+[a,b]*r+[U]; X=R['X']; Sm=[[X[0][0]//c,X[0][1]//c],[X[1][0]//c,X[1][1]//c]]
            res=certify(P,t,1,X,Sm,1,r,2*r+4,True)
        res['sqfree_proven']=sqfree_proven(res['D'])
        print(R['s'],res,flush=True)
