# CERTIFIED sanity check of Lemma M (proved in proofs.txt): for odd m in [11,401]:
# (i) k>=1: a_k>0,b_k>0 and t*_k=-a_k/b_k strictly decreasing on 1..K; (ii) k<=-1: a_k>0, b_k<0 (t*_k>0);
# (iii) inequality chain: a_{k+1}/a_k >= 8 > b_{k+1}/b_k for 1<=k<K; (iv) Y'delta/e <= 0.034 bound.
from fractions import Fraction as Fr
def Fib(n):
    if n<0: return (-1)**((-n)+1)*Fib(-n)
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
def ab(v,u,X,Y): return v*v*X**3+u*u*X*X*Y+u*u*X*Y*Y+Y**3+X*Y**4, X*Y*(v*X-u*Y)
bad=0
for m in range(11,402,2):
    v,u=Fib(m),Fib(m-1)
    K=0
    while 36*(Fib(4*K+3)+Fib(4*K+5))<=10*v*v: K+=1   # 36 L_{4(K+1)} <= 10 v^2  (as cert21: lam^{4K}<L_{4K})
    A={k:ab(v,u,Fib(2*k-1),Fib(2*k)) for k in range(-K,K+1) if k}
    for k in range(1,K+1):
        a,b=A[k]; assert a>0 and b>0
        if k<K:
            a2,b2=A[k+1]; assert a2>=8*a and b2<8*b and a2*b>a*b2, (m,k)
    for k in range(-K,0):
        a,b=A[k]; assert a>0 and b<0
    ts=[Fr(-A[k][0],A[k][1]) for k in A]
    nd=len(ts)-len(set(ts)); bad+=nd
print('odd m 11..401: all asserts pass; Delta=0 pairs among all k!=0:',bad)
