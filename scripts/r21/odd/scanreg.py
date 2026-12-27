import sys, json, time
sys.set_int_max_str_digits(0)
from red import points, shape, matP
from math import isqrt
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
a,b,c,r=map(int,sys.argv[1:5]); Vmax=int(sys.argv[5]); wmax=int(sys.argv[6]); Rmax=float(sys.argv[7])
Ws=[[]]+[[w,w] for w in range(1,wmax+1)]
for V in range(a+1,Vmax+1):
    for W in Ws:
        P=shape(a,b,c,r,V,W); h,g,_,h2=matP(P); A=g*g+a*g*h-c*c*h*h
        if A<=0 or isqrt(4*A)**2==4*A: continue
        R=float(pari.quadregulator(4*A))
        if R>Rmax: continue
        info,f=points(a,b,c,r,V,W,K=12,tmax_digits=3000)
        if f:
            print(json.dumps(dict(a=a,b=b,c=c,r=r,V=V,W=W,P=P,R=round(R,1),A=A,l=info['l'],t=[str(t) for t in f[:4]],tdig=[len(str(t)) for t in f[:4]])),flush=True)
