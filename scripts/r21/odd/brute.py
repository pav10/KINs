import sys; sys.set_int_max_str_digits(0)
from red import points, shape, matP
from math import isqrt
tot=0
for (a,b,c,r,V,W) in [(9,9,1,0,V,[]) for V in range(10,31)]+[(4,4,1,0,V,[]) for V in range(5,31)]+[(4,4,1,0,5,[1,1]),(9,9,1,0,10,[2,2]),(8,2,2,0,9,[])]:
    P=shape(a,b,c,r,V,W); h,g,_,h2=matP(P)
    K=200000; bf=[]
    for k in range(-50,K):
        t=g*h2+k*h; n0=h2*h2+k*g; x=n0-c*c; z=t-a
        if t>max(max(P),a) and n0>0:
            F=x*x+a*x*z-c*c*z*z
            if F>0 and isqrt(F)**2==F: bf.append(t)
    info,f=points(a,b,c,r,V,W,K=20)
    lim=g*h2+K*h
    ok=sorted(set(bf))==[t for t in f if t<lim]
    tot+=1
    if not ok or bf: print((a,b,c,r,V,W),'brute',bf[:5],'R',[t for t in f if t<lim][:5],ok)
print('shapes',tot)
