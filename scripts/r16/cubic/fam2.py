import sys; sys.path.insert(0,'.')
from cub import *
a=int(sys.argv[1]); b=int(sys.argv[2]); J=int(sys.argv[3])
pol=pari(f'(x^2-{a}*x-1)*(x-{b})-1')
K=Field(pol)
print('index',pari.sqrtint(pari.poldisc(pol)//pari.nfdisc(pol)),'disc',pari.nfdisc(pol))
seq={-1:1,0:0}
for k in range(1,2*J+4): seq[k]=a*seq[k-1]+seq[k-2]
rho=pari.Mod(pari('x'),pol)
for j in range(0,J):
    beta=seq[2*j-1]+seq[2*j]*rho
    print(j, K.indec(beta), int(pari.norm(beta)))
