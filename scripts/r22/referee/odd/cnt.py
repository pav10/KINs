import sys; sys.path.insert(0,'.')
from pts import shape, matP, pari
from math import isqrt
for r in (0,1,6,11,16,21,26,31,36):
    P=shape(16,1,4,r,(17,17)); h,g,_,h2=matP(P); A=g*g+16*g*h-16*h*h
    F=isqrt(4*A); F+= (F+1)**2-4*A < 4*A-F*F
    tot=sum(len(pari.qfbsolve(pari.Qfb(h,-2*g,16*h-16*g),n,1)) for d in pari.divisors(640) for n in (int(d),-int(d)))
    # local: which n|640 are represented by Q_P mod 4A*? quick genus test: Q(p,q) mod 8 and mod 5 and mod odd primes of A
    print('r',r,'4A-F^2',4*A-F*F,'5|F',F%5==0,'#rep orbits n|640:',tot, 'A mod 40',A%40,flush=True)
