import sys, json; sys.path.insert(0,'.')
sys.set_int_max_str_digits(0)
from cfscan import matP, shape, scan_shape
from math import isqrt, gcd
for c in map(int,sys.argv[1].split(',')):
  a,b=c*c,1; X=(a+1,a+1); e=a*a+4*c*c
  for r in range(0,int(sys.argv[2])):
    P=shape(a,b,c,r,X); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g
    F=isqrt(4*A); 
    if (F+1)**2-4*A < 4*A-F*F: F+=1
    k=4*A-F*F
    rd = (4*F)%k==0
    rec=dict(c=c,r=r,s=len(P)+1,l=l,k=k,F_mod_k=F%abs(k),RD=rd,Adig=len(str(A)))
    if rd:
        ts=scan_shape(a,b,c,r,X,int(sys.argv[3]))
        rec['t']=[str(t) for t in ts[:2]]; rec['tdig']=[len(str(t)) for t in ts[:3]]
    print(json.dumps(rec),flush=True)
