import sys; sys.path.insert(0,'.'); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from model2 import field, analyse
from rqf import QF, same_square_class
from math import isqrt
def issq(n): return n>=0 and isqrt(n)**2==n
def sym_witness(D):
    f=field(D); u,k=f['u'],f['k']
    out=[]
    for x in range(1,u):
        N=1+k*x*(u-x)
        a=1
        while k*a*a<N:
            if issq(N-k*a*a):
                ok = not any(issq(m) or (m%D==0 and issq(m//D)) for m in (N,k*N))
                out.append((x,a,isqrt(N-k*a*a),ok))
            a+=1
    return out
if __name__=='__main__':
    import json
    for D in map(int,sys.argv[1:]):
        w=sym_witness(D)
        f,res=analyse(D,want_all=True)
        m=max([r['ncls'] for r in res],default=0)
        print(D,'u',f['u'],'k',f['k'],'model_max',m,'symOK',any(t[3] for t in w), w[:4])
