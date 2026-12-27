import sys, json; sys.path.insert(0,'.')
from cfscan import matP, shape, scan_shape
from math import isqrt
import cypari2; pari=cypari2.Pari(); pari.allocatemem(10**9)
for c in map(int,sys.argv[1].split(',')):
  a,b=c*c,1; X=(a+1,a+1)
  for r in range(0,int(sys.argv[2])):
    P=shape(a,b,c,r,X); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g
    f=isqrt(A); k=A-f*f
    if (f+1)**2-A<k: f+=1; k=A-f*f
    R=float(pari.quadregulator(4*A)) if A<10**60 else -1
    ts=scan_shape(a,b,c,r,X,400)
    print(json.dumps(dict(c=c,r=r,s=len(P)+1,l=l,A=str(A) if A<10**30 else len(str(A)),f_mod=None,k=str(k),k_over_f=float(k)/f,R=round(R,2),t=[str(t) for t in ts[:3]],tdig=[len(str(t)) for t in ts[:3]])),flush=True)
