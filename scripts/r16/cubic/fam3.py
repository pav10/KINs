import sys; sys.path.insert(0,'.')
from cub import *
a=int(sys.argv[1]); N=int(sys.argv[2]); J=int(sys.argv[3])
pol=pari(f'x^3-{a}*{N}*x^2-({N}^2-1)*x+1')
K=Field(pol)
print('index',pari.sqrtint(pari.poldisc(pol)//pari.nfdisc(pol)),'disc',pari.nfdisc(pol),'roots',[float(pari.real(r)) for r in pari.polroots(pol)])
seq={-1:1,0:0}
for k in range(1,80): seq[k]=a*seq[k-1]+seq[k-2]
for k in range(-2,-80,-1): seq[k]=seq[k+2]-a*seq[k+1]
rho=pari.Mod(pari('x'),pol)
al=N; mu=rho
det=al**2+a*al*mu-mu**2
print('PD',tp(al),tp(det),'Ndet',pari.norm(det))
for k in range(-J,J+1):
    v=al*seq[2*k-1]+mu*seq[2*k]
    print(k, K.indec(v), int(pari.norm(v)))
