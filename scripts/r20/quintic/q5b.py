# odd-degree ansatz d=5: f = (x^2-x-1)B(x) + (e1 x + e0), B cubic, B(0)=e0+1, F(-u,v)=-v
import sys, numpy as np, mpmath as mp
mp.mp.dps=80
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
lam=(1+5**.5)/2; lp=-1/lam
def make(e1,e0,b3,b2,b1):
    B=[b3,b2,b1,e0+1]; f=[0]*6
    for i,c in enumerate([1,-1,-1]):
        for j,b in enumerate(B): f[i+j]+=c*b
    f[4]+=e1; f[5]+=e0
    return f
def Fh(f,x,y): d=len(f)-1; return sum(c*x**(d-i)*y**i for i,c in enumerate(f))
def screen(f,u,v):
    rr=np.roots([float(c) for c in f])
    if max(abs(rr.imag))>1e-7: return None
    r=sorted(rr.real)
    if not (r[0]>lp and r[-1]<lam and all(z>0 for z in r[1:])): return None
    if not all((u+v*z>0)==(z>0) for z in r): return None
    return r
if __name__=='__main__':
    m=int(sys.argv[1]); E=int(sys.argv[2]); F=fib(4*m+10); v,u=F[m],F[m-1]; inv=pow(u,-1,v)
    out=[]
    for e1 in range(-E,E+1):
     for e0 in range(-E,E+1):
      if e1==0: continue
      R=(u+v)*(e0*v*v-1)-e1*v**3
      for beta3 in range(-40,41):
        if beta3==0: continue
        b2_0=((R+beta3*u*u)*inv)%v
        for b2 in range(b2_0-60*v*v, 60*v*v, v):
          b1=(-beta3*u*u+b2*u-R)//v
          assert -beta3*u*u+b2*u-b1*v==R
          f=make(e1,e0,v*beta3,b2,b1)
          if Fh(f,-u,v)!=-v: print('bad'); sys.exit()
          r=screen(f,u,v)
          if r: out.append((max((r[0]-lp),(lam-r[-1]))*v*v,(e1,e0,v*beta3,b2,b1),[round(z,5) for z in r]))
    out.sort(); print(len(out))
    for o in out[:10]: print(o)
