import sys; sys.set_int_max_str_digits(0)
from math import isqrt
from sympy import factorint
for P,t,a,c in [([4,4,4,7,1,1,7,4,4,4],693312665238828190937272855467097,4,1),([2,8,2,10,1,1,10,2,8,2],295769114438127680663,8,2)]:
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    h,g,h2=p,q,s
    assert (t*g+h2)%h==0; n0=(t*g+h2)//h; assert h*n0-g*t==h2
    x=n0-c*c; z=t-a; F=x*x+a*x*z-c*c*z*z
    print(P, 't odd',t%2, 'F sq', isqrt(F)**2==F, 'D=',t*t+4*n0)
