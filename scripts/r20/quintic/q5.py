# quintic ansatz: f = (x^2-x-1)B(x) + s x(x-1), B cubic, B(0)=1, F(-u,v) = -v  (=> 1/zeta integral), f(0)=-1 (=> 1/psi integral)
import sys, itertools, mpmath as mp
mp.mp.dps=60
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
def make(m,s,b3,b2,b1):
    F=fib(4*m+10); v,u=F[m],F[m-1]
    B=[b3,b2,b1,1]                      # high->low
    # f = (x^2-x-1)B + s(x^2-x)
    f=[0]*6
    for i,c in enumerate([1,-1,-1]):
        for j,b in enumerate(B): f[i+j]+=c*b
    f[3]+=s; f[4]-=s
    return f,u,v
def Fhom(f,x,y):
    d=len(f)-1; return sum(c*x**(d-i)*y**i for i,c in enumerate(f))
def check(m,s,b3,b2,b1,verbose=False):
    if b3==0: return None
    f,u,v=make(m,s,b3,b2,b1)
    if Fhom(f,-u,v)!=-v: return None
    import numpy as np
    rr=np.roots([float(c) for c in f])
    if max(abs(rr.imag))>1e-9: return None
    r=sorted([mp.mpf(float(z)) for z in rr.real])
    if verbose: r=sorted([mp.re(z) for z in mp.polyroots(f,maxsteps=400,extraprec=400)])
    lam=(1+mp.sqrt(5))/2; lp=-1/lam
    ok = r[0]>lp and r[-1]<lam and all(z>0 for z in r[1:]) 
    zeta=[u+v*z for z in r]; sg=all((zeta[i]>0)==(r[i]>0) for i in range(5))
    if verbose: print(m,s,(b3,b2,b1),[mp.nstr(z,8) for z in r],'d1*v^2',mp.nstr((r[0]-lp)*v*v,5),'dn*v^2',mp.nstr((lam-r[-1])*v*v,5),'signs',sg)
    return ok and sg, r
if __name__=='__main__':
    m=int(sys.argv[1]); F=fib(4*m+10); v,u=F[m],F[m-1]
    found=0
    for s in range(1,6):
      # solve -beta3 u^2 + b2 u - b1 v = (u+v)(s v^2-1), b3 = v beta3 ; search small beta3,b2
      R=(u+v)*(s*v*v-1)
      for beta3 in range(-60*s*v,60*s*v+1, max(1,v//4)) if False else []: pass
      # target shape B ~ K x (x-r1)(x-r2) with K = b3 ; scan beta3, b2 over ranges, b1 determined
      for beta3 in range(-3*s*v,3*s*v+1):
        # b1 = (-beta3 u^2 + b2 u - R)/v integral => b2 u = R + beta3 u^2 mod v
        inv=pow(u,-1,v); b2_0=((R+beta3*u*u)*inv)%v
        for b2 in range(b2_0-6*s*v*v, 6*s*v*v, v):
            b1=(-beta3*u*u+b2*u-R)//v
            res=check(m,s,v*beta3,b2,b1)
            if res and res[0]:
                found+=1
                if found<=8: check(m,s,v*beta3,b2,b1,True)
      print('s',s,'found',found)
