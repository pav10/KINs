import sys; sys.path.insert(0,'.')
from cub import pari
a=int(sys.argv[1])
for b in range(int(sys.argv[2]),int(sys.argv[3])):
    pol=pari(f'(x^2-{a}*x-1)*(x-{b})-1')
    i=pari.sqrtint(pari.poldisc(pol)//pari.nfdisc(pol))
    if i==1: print(b, end=' ')
print()
