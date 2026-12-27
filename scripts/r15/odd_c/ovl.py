"""Even periods, J = j^2: the overlattice M = M_X + j M_X^# of the frame lattice (R14 Thm 22.4)."""
import sys; sys.path.insert(0,'.')
from olib import *
from fractions import Fraction as Fr
from math import lcm
def omega(D): return QF(D,Fr(1,2),Fr(1,2)) if D%4==1 else QF(D,0,1)
def tocoords(x, w):
    # x = p + q w
    q = x.b/w.b; p = x.a - q*w.a
    assert QF(x.D,p,0)+QF(x.D,q,0)*w == x
    return p, q
def hnf_rows(rows):
    """Z-basis of the lattice spanned by rational row vectors (length 4) via integer HNF."""
    den=1
    for r in rows:
        for v in r: den=lcm(den,Fr(v).denominator)
    A=[[int(Fr(v)*den) for v in r] for r in rows]
    n=4; basis=[]; 
    # simple HNF by repeated gcd elimination column by column
    M=[r[:] for r in A]; out=[]
    col=0
    while col<n:
        piv=[r for r in M if r[col]!=0]
        if not piv: col+=1; continue
        while len([r for r in M if r[col]!=0])>1:
            nz=sorted([r for r in M if r[col]!=0], key=lambda r: abs(r[col]))
            p=nz[0]
            for r in nz[1:]:
                q=r[col]//p[col]
                for k in range(n): r[k]-=q*p[k]
        p=[r for r in M if r[col]!=0][0]
        out.append(p); M=[r for r in M if r is not p and any(r)]
        col+=1
    assert len(out)==4
    return [[Fr(v,den) for v in r] for r in out]
def overlattice(D,G,j):
    w=omega(D); one=QF(D,1,0); z=QF(D,0,0)
    d=det2(G)
    Gi=[[G[1][1]/d,(z-G[0][1])/d],[(z-G[1][0])/d,G[0][0]/d]]
    gens=[(one,z),(w,z),(z,one),(z,w)]
    for k in range(2):
        v=(Gi[0][k]*QF(D,j,0), Gi[1][k]*QF(D,j,0))
        gens.append(v); gens.append((v[0]*w, v[1]*w))
    rows=[list(tocoords(a,w))+list(tocoords(b,w)) for (a,b) in gens]
    B=hnf_rows(rows)
    basis=[(QF(D,r[0],0)+QF(D,r[1],0)*w, QF(D,r[2],0)+QF(D,r[3],0)*w) for r in B]
    # index [M:M_X]_Z = 1/|det B|
    import itertools
    def det4(M):
        from sympy import Matrix
        return Matrix(M).det()
    idx=1/abs(det4([[Fr(x) for x in r] for r in B]))
    return basis, idx
def Bf(G,u,v): return u[0]*G[0][0]*v[0]+u[0]*G[0][1]*v[1]+u[1]*G[1][0]*v[0]+u[1]*G[1][1]*v[1]
def check_classical(D,G,basis):
    w=omega(D)
    for u in basis:
        for v in basis:
            x=Bf(G,u,v)
            p,q=tocoords(x,w)
            if p.denominator!=1 or q.denominator!=1: return False
    return True
if __name__=='__main__':
    from math import isqrt
    a,i,m=9,1,3
    for U in (10,11):
      for r in (1,2):
        P=[U]+[a]*(2*r+1)+[U]; h,g,h2,t0=tvals_any(P); dU=U*U-a*U-1
        J0=(dU*t0+2*U-a)//h
        cnt=0
        for jj in range(2,400):
            if (jj*jj-J0)%dU or jj*jj<J0: continue
            k=(jj*jj-J0)//dU; t=t0+k*h
            if t%2==0: continue
            D,y,n0,beta=sail(P,t)
            if not sqfree(D): continue
            G=frame_gram(beta,1,[[i,m],[m,a-i]])
            assert det2(G)==QF(D,jj*jj,0)*beta(len(P))
            basis,idx=overlattice(D,G,jj)
            ok=check_classical(D,G,basis)
            cl,pe=exact_sq_classes(D,G,basis)
            clX,peX=classes(D,G)
            print(dict(U=U,r=r,s=2*r+4,j=jj,J=jj*jj,D=D,index=idx,classical=ok,classes_M=len(cl),per_edge=pe,classes_MX=len(clX)),flush=True)
            cnt+=1
            if cnt>=3: break
