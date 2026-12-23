"""Full s=2 model evaluator: S_model = max(2, max over lattices with two values on E1 of #classes).
Lattice with 2 E1-values and >=1 E2-value <-> (X1, d, C): C^T diag(1,d) C = N1, Z = C (tau - k X1) C^-1 integral.
E2 values from the norm-1 vectors of G0 = diag(1,d) (two if d = 1)."""
import sys; sys.path.insert(0,'.'); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from model2 import field, X1_iter, matmul, solutions_C
from rqf import QF, same_square_class
from math import isqrt
from fractions import Fraction as F

def run(D, stop4=True):
    f=field(D); u,k,tau,mu=f['u'],f['k'],f['tau'],f['mu']
    one=QF(D,1,0)
    al=[one+j*mu for j in range(u+1)]
    best=2; wit=None; n3=0; n4=0
    for x1,x2,a in X1_iter(f):
        X=[[x1,a],[a,x2]]; X2=matmul(X,X)
        N1=[[(1 if i==j else 0)+tau*X[i][j]-k*X2[i][j] for j in range(2)] for i in range(2)]
        dN=N1[0][0]*N1[1][1]-N1[0][1]**2
        # d * det(C)^2 = dN
        c=1
        while c*c<=dN:
            if dN%(c*c)==0:
                d=dN//(c*c)
                for C in solutions_C(N1,(1,d)):
                    dC=C[0][0]*C[1][1]-C[0][1]*C[1][0]
                    if abs(dC)!=c: continue
                    adj=[[C[1][1],-C[0][1]],[-C[1][0],C[0][0]]]
                    M0=[[tau*(i==j)-k*X[i][j] for j in range(2)] for i in range(2)]
                    Zn=matmul(matmul(C,M0),adj)
                    if any(Zn[i][j]%dC for i in range(2) for j in range(2)): continue
                    Z=[[Zn[i][j]//dC for j in range(2)] for i in range(2)]
                    G0Z=[[Z[0][0],Z[0][1]],[d*Z[1][0],d*Z[1][1]]]
                    assert G0Z[0][1]==G0Z[1][0]
                    e2=[G0Z[0][0]]
                    if d==1: e2.append(G0Z[1][1])
                    vals=[al[x1],al[x2]]
                    for z in e2:
                        assert z%k==0
                        z//=k
                        assert 0<=z<=u,(D,X,C,d,z)
                        # eps Q(w) = 1 + z mu  -> class of eps*alpha_z
                        vals.append(f['eps']*al[z])
                    cls=[]
                    for v in vals:
                        if not any(same_square_class(v,cc) for cc in cls): cls.append(v)
                    nc=len(cls)
                    if nc==3: n3+=1
                    if nc==4: n4+=1
                    if nc>best: best=nc; wit=dict(X=X,d=d,C=C)
                    if best==4 and stop4: return f,best,wit,n3,n4
            c+=1
    return f,best,wit,n3,n4

if __name__=='__main__':
    import json,time
    out=sys.argv[1]
    for D in map(int,sys.argv[2:]):
        t=time.time()
        f,best,wit,n3,n4=run(D)
        rec=dict(D=D,u=f['u'],k=f['k'],S_model=best,wit=wit,n3=n3,sec=round(time.time()-t,2))
        print(json.dumps(rec),flush=True)
        open(out,'a').write(json.dumps(rec)+'\n')
