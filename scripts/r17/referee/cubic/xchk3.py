# brute-force all-layer count vs LLL enumeration, m = 13, 17 (own code; J basis from aud17 machinery)
import sys, mpmath as mp
sys.argv=['x']; import aud17 as A
from fractions import Fraction as Fr
mp.mp.dps=60
for m in (13,17):
    F=A.fib(100); v,u=F[m],F[m-1]; n=v*(v-u); cf=[n,-2*n,1,n]; K=A.Field(cf)
    rts=sorted(mp.re(r) for r in mp.polyroots(cf,maxsteps=400,extraprec=400))
    zp=K.mul([Fr(u),Fr(v),Fr(0)],[Fr(-1),Fr(1),Fr(0)]); g=[-x for x in K.inv([Fr(-1),Fr(1),Fr(0)])]
    Jb=[K.mul(zp,e) for e in ([Fr(1),Fr(0),Fr(0)],g,K.mul(g,g))]
    # w = element with largest psi^2 coefficient reduction: use plane Z+Z psi (saturation verified in aud17) + any basis vector with psi^2 coeff H
    import math
    # find w: integer combination with psi^2 coefficient = H (gcd)
    c2=[b[2] for b in Jb]; den=1
    for x in c2: den=den*x.denominator//math.gcd(den,x.denominator)
    ints=[int(x*den) for x in c2]
    # extended gcd combination
    def egcd(a,b):
        if b==0: return (a,1,0)
        g_,x,y=egcd(b,a%b); return (g_,y,x-(a//b)*y)
    g1,x1,y1=egcd(ints[0],ints[1]); g2,x2,y2=egcd(g1,ints[2])
    co=[x1*x2,y1*x2,y2]
    w=[sum(co[i]*Jb[i][l] for i in range(3)) for l in range(3)]
    wv=[mp.mpf(w[0].numerator)/w[0].denominator+mp.mpf(w[1].numerator)/w[1].denominator*r+mp.mpf(w[2].numerator)/w[2].denominator*r*r for r in rts]
    out=[]
    for k in range(-(m+1)//2,(m+1)//2+1):
        p=[F[2*k-1]+F[2*k]*r for r in rts]
        if min(p)<=0: out.append((k,'ntp')); continue
        cc=[rts[2]-rts[1],rts[0]-rts[2],rts[1]-rts[0]]
        phw=abs(sum(cc[j]*wv[j] for j in range(3))); zmax=int(max(abs(x) for x in cc)*sum(p)/phw)+1
        cnt=0; d=rts[2]-rts[0]; tol=mp.mpf(10)**-40
        for z in range(-zmax,zmax+1):
            lo=[-z*wv[j] for j in range(3)]; hi=[p[j]-z*wv[j] for j in range(3)]
            for y in range(int(mp.floor((lo[2]-hi[0])/d))-1,int(mp.ceil((hi[2]-lo[0])/d))+2):
                tl=max(lo[j]-y*rts[j] for j in range(3)); th=min(hi[j]-y*rts[j] for j in range(3))
                for x in range(int(mp.floor(tl)),int(mp.ceil(th))+1):
                    if all(x+y*rts[j]+z*wv[j]>tol and p[j]-x-y*rts[j]-z*wv[j]>tol for j in range(3)): cnt+=1
        out.append((k,cnt))
    print('m',m,'brute interior counts',out,flush=True)
