"""Independent cross-check (numerical, high precision): count b in J with 0 << b << p_k, b != 0, p_k.
J = zeta(psi-1) R_F computed by HNF in cert.py-style; enumeration over the full lattice J (all z layers)."""
import sys, math, mpmath as mp
from fractions import Fraction as Fr
import cypari2; pari=cypari2.Pari()
mp.mp.dps=60
from cert import lucas, coeffs
def Jbasis(n,c1,u,v):
    b=-2*n; c=c1; d=n+1-c1
    def mul(A,B):
        r=[Fr(0)]*5
        for i in range(3):
            for j in range(3): r[i+j]+=A[i]*B[j]
        for e in (4,3):
            t=r[e]; r[e]=0; r[e-1]+=t*Fr(-b,n); r[e-2]+=t*Fr(-c,n); r[e-3]+=t*Fr(-d,n)
        return r[:3]
    RF=[[Fr(1),0,0],[0,Fr(n),0],[0,Fr(b),Fr(n)]]
    zp=mul([Fr(u),Fr(v),Fr(0)],[Fr(-1),Fr(1),Fr(0)])
    Jb=[mul(zp,e) for e in RF]
    den=1
    for vec in Jb:
        for x in vec: den=den*Fr(x).denominator//math.gcd(den,Fr(x).denominator)
    M=pari.matrix(3,3,[int(Jb[j][i]*den) for i in range(3) for j in range(3)])
    H=pari.mathnf(M)
    return [[Fr(int(H[i,j]),den) for i in range(3)] for j in range(3)]  # columns as coord vectors
def count(n,c1,u,v,k,F):
    rts=sorted(mp.re(r) for r in mp.polyroots(coeffs(n,c1),maxsteps=400,extraprec=600))
    B=Jbasis(n,c1,u,v)
    conj=lambda vec:[sum(mp.mpf(vec[i].numerator)/vec[i].denominator*r**i for i in range(3)) for r in rts]
    w=conj(B[2]); e0=conj(B[0]); e1=conj(B[1])
    assert B[0]==[1,0,0] and B[1][1]==1
    p=[F[2*k-1]+F[2*k]*r for r in rts]
    c=[rts[2]-rts[1],rts[0]-rts[2],rts[1]-rts[0]]
    phiw=abs(sum(c[j]*w[j] for j in range(3)))
    zmax=int(max(abs(x) for x in c)*sum(p)/phiw)+1
    cnt=0; tol=mp.mpf(10)**-40
    for z in range(-zmax,zmax+1):
        lo=[-z*w[j] for j in range(3)]; hi=[p[j]-z*w[j] for j in range(3)]
        # x*e0+y*e1 with e1 = h01 + psi: write t = x + y*h01 so value t + y psi_j
        d=rts[2]-rts[0]
        ylo=int(mp.floor((lo[2]-hi[0])/d))-1; yhi=int(mp.ceil((hi[2]-lo[0])/d))+1
        for y in range(ylo,yhi+1):
            tlo=max(lo[j]-y*rts[j] for j in range(3)); thi=min(hi[j]-y*rts[j] for j in range(3))
            for t in range(int(mp.floor(tlo))-1,int(mp.ceil(thi))+2):
                vals=[t+y*rts[j]+z*w[j] for j in range(3)]
                if all(vals[j]>tol and p[j]-vals[j]>tol for j in range(3)): cnt+=1
    return cnt
if __name__=='__main__':
    n,c1,u,v,K=[int(s) for s in sys.argv[1:6]]
    F=lucas(K+3)
    print([ (k,count(n,c1,u,v,k,F)) for k in range(-K,K+1)])
