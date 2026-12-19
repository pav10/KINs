import sys, itertools
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from complete import FieldData
from rqf import QF
from fractions import Fraction as F
q=int(sys.argv[1]); t=q**8-q*q-1; D=t*t-4*q*q
fd=FieldData(D); eta=fd.eps; g=QF(D,F(t,2),F(1,2)); gc=g.conj()
gc4=gc*gc*gc*gc; assert eta==(QF(D,1)+g)/gc4
w=QF(D,F(1,2),F(1,2))
al=gc*gc; be=eta*gc*gc; bb=QF(D,-1)
x=(gc*F(1,q), gc*gc*gc*F(1,q))
e1=(QF(D,1),QF(D,0)); e2=(QF(D,0),QF(D,1))
def Bf(u,v): return u[0]*al*v[0]+bb*(u[0]*v[1]+u[1]*v[0])+u[1]*be*v[1]
names={}
for i in range(-1,2):
  for j in range(0,5):
    for k in range(0,5):
      z=(eta if i==1 else eta.conj() if i==-1 else QF(D,1))
      for _ in range(j): z=z*g
      for _ in range(k): z=z*gc
      names[(z.a,z.b)]=(i,j,k)
print('Q(x)',names.get((Bf(x,x).a,Bf(x,x).b)),'B(x,e2)',Bf(x,e2),'B(x,e1)',Bf(x,e1))
R=[QF(D,a)+QF(D,b)*w for a in range(-3,4) for b in range(-2,3)]
units=[QF(D,1),gc,g,gc*gc,g*g]
found=set()
for a in R:
  for b in R:
    for c in units+[ -u for u in units]+[QF(D,0)]:
      v=tuple(a*x[i]+b*e2[i]+c*e1[i] for i in range(2))
      Qv=Bf(v,v); key=(Qv.a,Qv.b)
      if key in names and names[key] not in found:
        found.add(names[key]); print(names[key],'a',a,'b',b,'c',c)
print('---- extended')
mons=[]
for i in (-1,0,1):
  for j in range(0,4):
    for k in range(0,4):
      z=(eta if i==1 else eta.conj() if i==-1 else QF(D,1))
      for _ in range(j): z=z*g
      for _ in range(k): z=z*gc
      mons.append(((i,j,k),z))
smallc=[QF(D,s) for s in (-2,-1,1,2)]
target={(1,0,1),(1,0,3),(-1,1,0),(-1,3,0)}
for (na,ma) in mons:
  for (nb,mb) in mons:
    for sa in smallc:
      for sb in smallc+[QF(D,0)]:
        a=sa*ma; b=sb*mb
        v=tuple(a*x[i]+b*e2[i] for i in range(2))
        Qv=Bf(v,v); key=(Qv.a,Qv.b)
        if key in names and names[key] in target:
          print(names[key],'a',sa,na,'b',sb,nb); target.discard(names[key])
