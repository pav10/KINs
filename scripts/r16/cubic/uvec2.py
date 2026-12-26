import numpy as np, itertools, mpmath as mp
from uvec import roots
ns=[101,103,107,109,113]
R=[roots(n) for n in ns]
C=np.array(list(itertools.product(range(-3,4),repeat=3)),dtype=float)
B=np.array(list(itertools.product(range(-8,9),repeat=3)),dtype=float)
cs=np.arange(-8,9,dtype=float)
good=None
for n,r in zip(ns,R):
    P=np.vstack([r**2,r,np.ones(3)])
    Cv=C@P; Bv=B@P
    A=(n*n*Cv)[:,None,None,:]+(n*Bv)[None,:,None,:]+cs[None,None,:,None]
    N=np.prod(A,axis=3)
    ok=(np.abs(np.abs(N)-1)<1e-3)
    good=ok if good is None else good&ok
idx=np.argwhere(good)
for i,j,k in idx[:30]:
    r=R[0]; n=ns[0]
    A=n*n*(C[i]@np.vstack([r**2,r,np.ones(3)]))+n*(B[j]@np.vstack([r**2,r,np.ones(3)]))+cs[k]
    print(C[i],B[j],cs[k],np.sign(A))
