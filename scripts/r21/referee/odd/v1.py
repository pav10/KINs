import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys; sys.set_int_max_str_digits(0)
sys.path.insert(0,(_R + '/scripts/r16/odd'))
from math import isqrt
import pellsolve
P=[9,10,10,9]; a,c=9,1; t=3563049
p,q,r,s=1,0,0,1
for x in P: p,q,r,s=p*x+q,p,r*x+s,r
h,g,g2,h2=p,q,r,s; print('M',h,g,g2,h2,h*h2-g*g)
print('(tg+h2)%h',(t*g+h2)%h); n0=(t*g+h2)//h; print('n0',n0,'h n0 - g t',h*n0-g*t,'h2',h2)
x=n0-c*c; z=t-a; F=x*x+a*x*z-c*c*z*z; print('F',F,isqrt(F)**2==F, isqrt(F))
D=t*t+4*n0; print('D',D)
# CF of y=[t;P,y]: y root of y^2 - t y - n0 = 0 ; check D = t^2+4n0
h_,t0,al,be,ga=pellsolve.Fcoef(P,a,c); k=(t-t0)//h; print('t0',t0,'k',k,(t-t0)%h, al*k*k+be*k+ga==F)
print('al',al,'be',be,'ga',ga,'N0',be*be-4*al*ga)
out=pellsolve.solve(P,a,c,maxsol=10,iters=30)
print([(len(str(kk)),len(str(tt))) for kk,tt,j in out]); print('found?', any(tt==t for kk,tt,j in out))
# brute force k range
bf=[]
for kk in range(0,k+10):
    if al*kk*kk+be*kk+ga>0:
        v=al*kk*kk+be*kk+ga
        if isqrt(v)**2==v: bf.append((kk,t0+kk*h,(t0+kk*h)%2))
print('brute',bf)
