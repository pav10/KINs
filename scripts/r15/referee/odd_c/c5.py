import sys; sys.path.insert(0,'.')
import cert
def psf(d):
    f=cert.pari.factor(d); ps=[int(x) for x in f[0]]; es=[int(x) for x in f[1]]
    return all(e==1 for e in es) and all(bool(cert.pari.isprime(p)) for p in ps), {str(p):e for p,e in zip(ps,es)}
cert.prove_squarefree=psf
from c2 import uni
print(uni(1,6,38,3,[[2,3],[3,4]],"s10 claimed D=1082436374994"))
print(uni(1,4,17,22,[[1,2],[2,3]],"s48"))
