import sys; sys.path.insert(0,'.')
import cert
def psf(d):
    f=cert.pari.factor(d); ps=[int(x) for x in f[0]]; es=[int(x) for x in f[1]]
    return all(e==1 for e in es) and all(bool(cert.pari.isprime(p)) for p in ps), {str(p):e for p,e in zip(ps,es)}
cert.prove_squarefree=psf
from c2 import uni
print(uni(3,4,52,15,[[5,6],[6,7]],"s34"))
