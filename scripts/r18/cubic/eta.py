import mpmath as mp
from family import data, coeffs
mp.mp.dps=80
lam=(1+mp.sqrt(5))/2; lamp=-1/lam
for m in (11,17,23,29,47,83):
    d=data(m); v=d['v']
    for s in (0,1,10,10**6):
        j=(v+1)//2+v*s
        cf,n1,n=coeffs(d,j)
        r=sorted([mp.re(z) for z in mp.polyroots(cf,maxsteps=500,extraprec=400)])
        print(m,s,'v^2*(psi1-lam\')=%.4f v^2*(psi2-1)=%.4f v^2*(lam-psi3)=%.4f'%((r[0]-lamp)*v*v,(r[1]-1)*v*v,(lam-r[2])*v*v))
