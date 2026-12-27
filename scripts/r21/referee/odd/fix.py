import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, json; sys.set_int_max_str_digits(0)
sys.path.insert(0,(_R + '/scripts/r16/odd'))
from math import isqrt
from fractions import Fraction as Fr
import cypari2
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def Fcoef(P,a,c):
    h,g,_,h2=matP(P); t0=(-h2*pow(g,-1,h))%h
    def F(k):
        t=t0+k*h; n0=(t*g+h2)//h; x=n0-c*c; z=t-a; return x*x+a*x*z-c*c*z*z
    f0,f1,f2=F(0),F(1),F(2); al=(f2-2*f1+f0)//2; be=f1-f0-al
    return h,t0,al,be,f0
def solve_all(pari,P,a,c,TMAX=10**40):
    h,t0,al,be,ga=Fcoef(P,a,c); N0=be*be-4*al*ga; Dl=4*al
    if al<=0 or isqrt(Dl)**2==Dl: return None
    pari(f'K=bnfinit(x^2-{Dl},1)')
    sols=pari(f'[ [polcoef(lift(s),0), polcoef(lift(s),1)] | s<-bnfisintnorm(K,{N0})]')
    fu=pari('lift(K.fu[1])')
    fr=lambda z: Fr(int(pari.numerator(z)),int(pari.denominator(z)))
    U=(fr(pari.polcoef(fu,0)),fr(pari.polcoef(fu,1)))
    mul=lambda p,q:(p[0]*q[0]+Dl*p[1]*q[1], p[0]*q[1]+p[1]*q[0])
    if U[0]**2-Dl*U[1]**2==-1: U=mul(U,U)
    Ui=(U[0],-U[1])
    Xmax=2*al*(TMAX//h+2)+abs(be)
    out=set()
    for z in sols:
        b=(fr(z[0]),fr(z[1]))
        for W in (U,Ui):
            v=b; 
            for it in range(10**6):
                for sg in (1,-1):
                    X=sg*v[0]
                    if X.denominator==1 and v[1].denominator==1:
                        X=int(X)
                        if (X-be)%(2*al)==0:
                            k=(X-be)//(2*al); t=t0+k*h
                            if k>=0 and t%2==1 and t>max(P) and t<=TMAX: out.add(t)
                if abs(v[0])>4*Xmax and it>2: break
                v=mul(v,W)
    return sorted(out)
if __name__=='__main__':
    k0,w=int(sys.argv[1]),int(sys.argv[2]); which=sys.argv[3]
    pari=cypari2.Pari(); pari.allocatemem(10**9)
    if which=='ps2':
        shapes=[(4,4,1),(6,6,1),(8,8,1),(9,9,1),(8,2,2),(12,3,2),(16,4,2),(10,10,1)]
        jobs=[(sh,1,V,[]) for sh in shapes for V in range(sh[0]+1,sh[0]+41)]
        jobs+=[(sh,1,V,[x,x]) for sh in shapes[:5] for V in range(sh[0]+1,sh[0]+9) for x in range(1,7)]
        cap=10**11
    else:
        shapes=[(4,4,1),(6,6,1),(8,8,1),(9,9,1),(10,10,1),(8,2,2),(12,3,2),(16,4,2),(18,2,3),(27,3,3)]
        jobs=[(sh,r,V,W) for r in (1,2) for sh in shapes for V in range(sh[0]+1,sh[0]+13) for W in [[]]+[[x,x] for x in range(1,11)]]
        cap=10**11
    for idx,(sh,r,V,W) in enumerate(jobs):
        if idx%w!=k0: continue
        a,b,c=sh; L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
        h,t0,al,be,ga=Fcoef(P,a,c)
        if 4*al>cap: continue
        try: res=solve_all(pari,P,a,c)
        except Exception as e: print(json.dumps(dict(P=P,err=str(e)[:80])),flush=True); continue
        if res: print(json.dumps(dict(a=a,b=b,c=c,r=r,V=V,W=W,P=P,t=[str(t) for t in res[:4]])),flush=True)
    print('done',k0,flush=True)
