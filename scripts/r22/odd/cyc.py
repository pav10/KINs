import sys; sys.path.insert(0,'.')
from cfscan import matP, shape
from math import isqrt
import cypari2; pari=cypari2.Pari()
c=4; a=16; b=1
for r in (1,6,0,2):
    P=shape(a,b,c,r,(17,17)); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g
    q=pari(f'Qfb({h},{-2*g},{h*c*c-a*g})')
    # walk the reduced cycle: first coefficients
    f=pari.qfbred(q); seen=[]; 
    for _ in range(400):
        seen.append(int(f[0])); f=pari.qfbred(f,1)  # one rho step
    co=sorted(set(seen),key=abs)
    print('r',r,'A',A,'h',h,'cycle coeffs (smallest):',co[:12], 'disc', 4*A, 'h(4A)=',pari.qfbclassno(4*A))
    # principal cycle
    f=pari.qfbred(pari(f'Qfb(1,{2*isqrt(A)},{isqrt(A)**2-A})')); s2=[]
    for _ in range(400): s2.append(int(f[0])); f=pari.qfbred(f,1)
    print('    principal cycle coeffs:',sorted(set(s2),key=abs)[:12])
