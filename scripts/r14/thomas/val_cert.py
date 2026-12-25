"""Validate dom.py pair finder on a certificate lattice (cone-1 targets, viewed as cone 0 of uQ)."""
import sys, json
sys.path.insert(0,__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from fractions import Fraction as Fr
import cypari2; pari=cypari2.Pari()
import dom
rec=json.loads(open(sys.argv[1]).readline()); a=rec['a']; b=2*a+3
pol=pari(f"y^3-{3*a+3}*y^2+{a*b}*y-1"); rho=pari.Mod(pari('y'),pol); theta=rho*(rho-a); u=1/rho
G=[[1+rec['i']*theta, rec['t']*theta],[rec['t']*theta,1+rec['j']*theta]]
def vec(c):
    c=[pari(Fr(x).numerator)/Fr(x).denominator for x in c]
    return [c[0]+c[1]*rho+c[2]*rho**2, c[3]+c[4]*rho+c[5]*rho**2]
def B(x,y): return sum(x[s]*G[s][t]*y[t] for s in range(2) for t in range(2))
def cmn(z):
    L=pari.lift(z); c0,c1,c2=[int(pari.polcoef(L,i,'y')) for i in range(3)]
    return (c0+(c1+a*c2)*a, -(c1+a*c2), c2)
ws=[vec(v) for m,n,v in rec['cone1']]
ws=ws+[[-x for x in w] for w in ws]
Bp=lambda x,y: cmn(u*B(x,y))
doms=[]
for x in ws:
    for y in ws:
        d=[y[0]-x[0],y[1]-x[1]]
        if d==[0,0]: continue
        if Bp(d,d)[0]==0: doms.append((x,d))
keys=set()
for x,d in doms:
    for z,d2 in doms:
        if [str(t) for t in d]!=[str(t) for t in d2] or Bp(x,z)[0]!=0: continue
        xd=[x[0]+d[0],x[1]+d[1]]; zd=[z[0]+d[0],z[1]+d[1]]
        keys.add((Bp(d,d),Bp(x,x),Bp(xd,xd),Bp(x,d),Bp(z,z),Bp(zd,zd),Bp(z,d),Bp(x,z)))
print('pairs in cert:',len(keys), 'deltas', {k[0] for k in keys})
dom.enumerate_configs(a, deltas={k[0] for k in keys})
P=set()
for r in dom.PAIRS:
    d,a1,a2,b1,c1,c2,b2,g=r; P.add((d,a1,a2,b1,c1,c2,b2,g)); P.add((d,c1,c2,b2,a1,a2,b1,g))
print('found',sum(k in P for k in keys),'of',len(keys))
for k in keys:
    if k not in P: print('MISS',k)
