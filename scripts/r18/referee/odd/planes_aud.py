"""Independent referee check of Theorem G' / Lemmas 1.2-1.4 on GENERAL planes (not just frames).
Own sail construction (no gen.py). Planes: Gram [[g1,beta],[beta,g2]] for left points g1!=g2, beta=(b0,b1) in a box,
plus all integral overlattices of index 2,3 (and 4 via two steps not done). Exact integer arithmetic."""
import sys, random, itertools
from math import isqrt
from fractions import Fraction as F
def sail(P):
    n=len(P); b={-1:(1,0),0:(0,1)}
    for i in range(1,n+1): b[i]=(b[i-2][0]+P[i-1]*b[i-1][0], b[i-2][1]+P[i-1]*b[i-1][1])
    g,h=b[n]; h2=b[n-1][0]; assert b[n-1][1]==g and h*h2-g*g==1
    c=n//2; pts={}
    for j in range(c):
        al=b[2*j-1]; mu=b[2*j]; u=P[2*j]
        for k in range(u+1): pts[(al[0]+k*mu[0],al[1]+k*mu[1])]=(j,k)
    V=[b[2*k-1] for k in range(c+1)]
    return dict(h=h,g=g,h2=h2,c=c,pts=pts,V=V,b=b)
def ip(S,a,b_):  # <a,b> = -det(tau a, b) ; Gram [[h,-g],[-g,h2]]
    h,g,h2=S['h'],S['g'],S['h2']; return h*a[0]*b_[0]-g*(a[0]*b_[1]+a[1]*b_[0])+h2*a[1]*b_[1]
def gw(S,G,w):  # matrix of u -> <w,Phi(u)>, G=(Gp,Gq) each (A,B,C)
    a=ip(S,w,(1,0)); bb=ip(S,w,(0,1)); Gp,Gq=G
    return tuple(a*Gp[i]+bb*Gq[i] for i in range(3))
def dt(M): return M[0]*M[2]-M[1]*M[1]
def limpos(S,G):
    Gp,Gq=G; h,g=S['h'],S['g']
    if Gq[0]<0 or Gq[2]<0 or dt(Gq)<0: return False
    M=tuple(h*Gp[i]-g*Gq[i] for i in range(3))
    return M[0]>0 and dt(M)>0
def ev(M,u): return M[0]*u[0]*u[0]+2*M[1]*u[0]*u[1]+M[2]*u[1]*u[1]
def short(M,R):  # u/± with M(u) <= R, M pd integral
    A,B,C=M; d=dt(M); out=[]
    ymax=isqrt(A*R//d)+1
    for y in range(0,ymax+1):
        # A x^2+2Bxy+Cy^2<=R
        disc=B*B*y*y-A*(C*y*y-R)
        if disc<0: continue
        r=isqrt(disc)+1
        for x in range((-B*y-r)//A-1,(-B*y+r)//A+2):
            if (y>0 or x>0) and ev(M,(x,y))<=R: out.append((x,y))
    return out
def issq(n): return n>=0 and isqrt(n)**2==n
def analyse(S,G,stats):
    Gp,Gq=G; h,g=S['h'],S['g']; c=S['c']; pts=S['pts']
    M1=tuple(h*Gp[i]-g*Gq[i] for i in range(3))   # = g_1 = h*phi
    R=max(h*p-g*q for (p,q) in pts)
    vals=set()
    for u in short(M1,R):
        v=(ev(Gp,u),ev(Gq,u))
        if v in pts: vals.add(v)
    nV=len(vals)
    # N(w) = det g_w as quadratic form in w: split iff disc square
    e=[gw(S,G,(1,0)),gw(S,G,(0,1)),gw(S,G,(1,1))]
    N00=dt(e[0]); N11=dt(e[1]); N01=dt(e[2])-N00-N11  # N(a,b)=N00 a^2+N01 ab+N11 b^2
    split=issq(N01*N01-4*N00*N11)
    rank1 = (Gp[0]*Gq[1]-Gp[1]*Gq[0],Gp[0]*Gq[2]-Gp[2]*Gq[0],Gp[1]*Gq[2]-Gp[2]*Gq[1])==(0,0,0)
    V=S['V']; U=[k for k in range(1,c+1) if dt(gw(S,G,V[k]))==1]
    # per-edge (Lemma 1.2)
    H=set()
    for v in vals:
        j,k=pts[v]; H.add(j)
        if k==0 and j>0: H.add(j-1)
    for i in range(c):
        on=[v for v in vals if (lambda jk: jk[0]==i or (jk[1]==0 and jk[0]==i+1))(pts[v])]
        assert len(on)<=1+(1 if (c-i) in U else 0),('L1.2',G,i)
    if split and not rank1: assert len(U)<=1,('L1.4',G,U)
    if not split:
        for k in U:   # Lemma 1.3: T = g_{iw} definite; values on one side
            w=V[k]
            # sign of det(w,Phi(u)) constant on vals ; T matrix via det
            T=tuple(w[0]*Gq[i]-w[1]*Gp[i] for i in range(3))
            assert dt(T)>0,('L1.3',G,k)
            sg=set((w[0]*v[1]-w[1]*v[0]>0) - (w[0]*v[1]-w[1]*v[0]<0) for v in vals)
            assert 0 not in sg and len(sg)<=1,('L1.3side',G,k)
    assert nV<=c+1,('G',S['c'],G,sorted(vals))
    stats['planes']+=1; stats['split']+=split; stats['max']=max(stats['max'],nV-c)
    stats['hist'][nV]=stats['hist'].get(nV,0)+1
    if not split and U: stats['nsunit']+=1
    return nV
def overl(G,m):
    Gp,Gq=G
    for x in range(m):
        for z in range(m):
            if (x,z)==(0,0): continue
            # new basis: if z!=0 ... use HNF basis: vectors ((x,z)/m, e) ; simpler: generic via basis (w=(x,z)/m, e1 or e2)
            # integrality: B(w,e_i), Q(w) integral in both p,q parts
            def B(M,a,b_): return M[0]*a[0]*b_[0]+M[1]*(a[0]*b_[1]+a[1]*b_[0])+M[2]*a[1]*b_[1]
            ok=True
            for M in (Gp,Gq):
                if B(M,(x,z),(1,0))%m or B(M,(x,z),(0,1))%m or B(M,(x,z),(x,z))%(m*m): ok=False
            if not ok: continue
            # basis of Z^2 + Z w : choose e with det(w,e)=1/m
            from math import gcd
            if gcd(gcd(x,z),m)!=1: continue
            # find integers (a,b) with x*b - z*a = 1 mod m ... use basis {w, e} with e in Z^2, det = (x b - z a)/m = 1/m
            sol=None
            for a in range(-m,m+1):
                for b_ in range(-m,m+1):
                    if x*b_-z*a==1: sol=(a,b_);break
                if sol: break
            if not sol: continue
            a,b_=sol
            def newG(M):
                Qw=B(M,(x,z),(x,z)); Bwe=B(M,(x,z),(a,b_)); Qe=B(M,(a,b_),(a,b_))
                assert Qw%(m*m)==0 and Bwe%m==0
                return (Qw//(m*m), Bwe//m, Qe)
            yield (newG(Gp),newG(Gq))
def run(P,B,stats,ov=(2,3)):
    S=sail(P); L=list(S['pts'])
    for g1,g2 in itertools.combinations(L,2):
        for b0 in range(-B,B+1):
            for b1 in range(-B,B+1):
                G=((g1[0],b0,g2[0]),(g1[1],b1,g2[1]))
                if not limpos(S,G): continue
                analyse(S,G,stats)
                for m in ov:
                    for G2 in overl(G,m):
                        if limpos(S,G2): analyse(S,G2,stats); stats['ovl']+=1
if __name__=='__main__':
    B=int(sys.argv[1]); mode=sys.argv[2]
    stats=dict(planes=0,split=0,max=-99,hist={},nsunit=0,ovl=0)
    if mode=='list':
        Ps=[eval(a) for a in sys.argv[3:]]
    else:
        random.seed(int(sys.argv[3])); Ps=[]
        for _ in range(int(sys.argv[4])):
            half=[random.randint(1,random.choice([3,5,9])) for _ in range(random.randint(1,4))]; Ps.append(half+half[::-1])
    for P in Ps:
        run(P,B,stats)
    print(stats)
