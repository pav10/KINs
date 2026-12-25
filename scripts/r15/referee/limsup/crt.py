import sys; sys.path.insert(0,'.')
from kq import *
from cert_aud import certify, pari
import sympy as sp
from math import gcd
U,a,r,i,mX=int(sys.argv[1]),9,int(sys.argv[2]),1,3
P=runP(U,a,r); (h,g),(_,h2)=matP(P); c1=U*U-a*U-1
t0=(-h2*pow(g,-1,h))%h
J0=(c1*t0+2*U-a)//h
mstar=pow(pow(U,r+1,c1),-1,c1)
def tof(m): return (h*m*m-(2*U-a))//c1
if tof(mstar)%2==0: mstar+=c1
assert tof(mstar)%2==1
l=sp.symbols('l'); m=mstar+2*c1*l
t=sp.expand((h*m**2-(2*U-a))/c1); n0=sp.expand((t*g+h2)/h)
assert all(sp.Rational(c).q==1 for c in sp.Poly(t,l).all_coeffs()), "t not integral poly"
assert all(sp.Rational(c).q==1 for c in sp.Poly(n0,l).all_coeffs())
beta={-1:(1,0),0:(0,1)}
for k,x in enumerate(P,1): beta[k]=(x*beta[k-1][0]+beta[k-2][0], x*beta[k-1][1]+beta[k-2][1])
al=lambda j: beta[2*j-1]; mu=lambda j: beta[2*j]
Fs={}
for j in range(r+2):
    A=al(j) if j else (al(0)[0]+(U-a)*mu(0)[0], al(0)[1]+(U-a)*mu(0)[1])
    c,d=A[0]+i*mu(j)[0], A[1]+i*mu(j)[1]
    Fs['N%d'%j]=sp.Poly(sp.expand(c*c+c*d*t-n0*d*d),l)
Fs['L1']=sp.Poly(sp.expand(h*t+2*g-2),l); Fs['L2']=sp.Poly(sp.expand(h*t+2*g+2),l)
Dp=sp.Poly(sp.expand(t*t+4*n0),l)
assert sp.expand(Fs['L1'].as_expr()*Fs['L2'].as_expr()-h*h*Dp.as_expr())==0
bad=2*c1*h
for nm,f in Fs.items():
    bad*=int(f.LC())*int(sp.discriminant(f))
names=list(Fs)
for x in range(len(names)):
    for y in range(x+1,len(names)):
        R=int(sp.resultant(Fs[names[x]],Fs[names[y]])); assert R!=0; bad*=R
chosen={}; used=set()
for nm,f in Fs.items():
    p=3
    while True:
        p=int(sp.nextprime(p))
        if p in used or bad%p==0: continue
        rts=[z for z in range(p) if f.eval(z)%p==0]
        if rts: break
    # lift: find l mod p^2 with p || f(l)
    for z0 in rts:
        for z in [z0+p*e for e in range(p)]:
            v=int(f.eval(z))
            if v%p==0 and v%(p*p)!=0: chosen[nm]=(p,z); break
        if nm in chosen: break
    used.add(p)
print("CRT primes:",chosen)
mods=[p*p for p,_ in chosen.values()]; res=[z for _,z in chosen.values()]
L0=int(sp.ntheory.modular.crt(mods,res)[0]); Mod=1
for q in mods: Mod*=q
print("class l ==",L0,"mod",Mod)
found=0; ll=L0
while found<int(sys.argv[3]):
    mm=mstar+2*c1*ll; tt=tof(mm)
    if tt>U:
        Dv=tt*tt+4*((tt*g+h2)//h)
        L1v=int(Fs['L1'].eval(ll)); L2v=int(Fs['L2'].eval(ll))
        assert L1v*L2v==h*h*Dv
        from collections import Counter
        ex=Counter()
        for Lv in (L1v,L2v):
            fa=pari.factor(Lv)
            for p_,e_ in zip(fa[0],fa[1]):
                assert pari.isprime(p_); ex[int(p_)]+=int(e_)
        for p_,e_ in Counter({int(p_):int(e_) for p_,e_ in zip(pari.factor(h)[0],pari.factor(h)[1])}).items(): ex[p_]-=2*e_
        if all(e_<=1 for e_ in ex.values()):
            vals={nm:int(f.eval(ll)) for nm,f in Fs.items()}
            vchk=all(vals[nm]%p==0 and vals[nm]%(p*p)!=0 for nm,(p,_) in chosen.items()) and \
                 all(vals[n2]%p!=0 for nm,(p,_) in chosen.items() for n2 in Fs if n2!=nm)
            res_=certify(U,a,r,i,mX,tt,check_sf=False); res_['squarefree_via_L1L2']=True
            res_["l"]=ll; res_["valuations_ok"]=vchk; print(res_); found+=1
    ll+=Mod
