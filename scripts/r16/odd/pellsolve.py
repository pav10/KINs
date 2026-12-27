# find admissible t (t = t0 + k h, k >= 0, t odd) with N(det G_S) = F(k) a perfect square, via X^2 - 4 al j^2 = N0
import sys, time
sys.set_int_max_str_digits(0)
from math import isqrt, gcd
import cypari2; pari=cypari2.Pari(); pari.allocatemem(4*10**9)
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def Fcoef(P,a,c):
    h,g,_,h2=matP(P); t0=(-h2*pow(g,-1,h))%h
    def F(k):
        t=t0+k*h; n0=(t*g+h2)//h; x=n0-c*c; z=t-a; return x*x+a*x*z-c*c*z*z
    f0,f1,f2=F(0),F(1),F(2)
    al=(f2-2*f1+f0)//2; be=f1-f0-al; ga=f0
    return h,t0,al,be,ga
def solve(P,a,c,maxsol=6,iters=60):
    h,t0,al,be,ga=Fcoef(P,a,c)
    N0=be*be-4*al*ga; Dl=4*al
    if isqrt(Dl)**2==Dl: return []
    # fundamental solutions of X^2 - Dl Y^2 = N0 via PARI bnfisintnorm in Q(sqrt(Dl))
    from fractions import Fraction as Fr
    sols=pari(f'my(K=bnfinit(x^2-{Dl},1)); [ [polcoef(lift(s),0), polcoef(lift(s),1)] | s<-bnfisintnorm(K,{N0})]')
    fu=pari(f'my(K=bnfinit(x^2-{Dl},1)); lift(K.fu[1])')
    def fr(z): return Fr(int(pari.numerator(z)),int(pari.denominator(z)))
    U=(fr(pari.polcoef(fu,0)),fr(pari.polcoef(fu,1)))
    def mul(p,q): return (p[0]*q[0]+Dl*p[1]*q[1], p[0]*q[1]+p[1]*q[0])
    if U[0]**2-Dl*U[1]**2==-1: U=mul(U,U)
    assert U[0]**2-Dl*U[1]**2==1
    out=[]
    base=[(fr(z[0]),fr(z[1])) for z in sols]
    for (X,Y) in base:
        for sgn in (1,-1):
            v=(sgn*X,Y)
            for it in range(iters):
                for (xx,yy) in ((v[0],v[1]),(v[0],-v[1])):
                    if xx.denominator==1 and yy.denominator==1:
                        xx=int(xx); yy=int(yy)
                        if (xx-be)%(2*al)==0:
                            k=(xx-be)//(2*al)
                            if k>=0:
                                t=t0+k*h
                                if t%2==1 and t>max(P):
                                    assert al*k*k+be*k+ga==yy*yy
                                    out.append((k,t,abs(yy)))
                v=mul(v,U)
    out=sorted(set(out))
    return out[:maxsol]
if __name__=='__main__':
    for (a,b,c,V,W,r) in [(4,1,2,19,[5,5],1),(9,9,1,10,[],0),(4,4,1,5,[],1)]:
        L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
        t=time.time(); print((a,b,c,V,W,r), [(k if k<10**6 else len(str(k)), len(str(t))) for k,t,j in solve(P,a,c,iters=8)[:4]], round(time.time()-t,1),flush=True)
