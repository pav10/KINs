"""Test of the Split Lemma (no spectral/congruence hypotheses): P1 = I3, M = S^T S (det 1), A = wI - M > 0,
A with >= 2 norm-1 vectors  =>  exists x with |x|^2 = M(x) = 1 and A(x, norm-1 vectors of A) = 0."""
import itertools, random, m8
random.seed(1); tested=0; ok=0
vecs=[v for v in itertools.product(range(-2,3),repeat=3) if any(v)]
for trial in range(200000):
    S=[list(random.choice(vecs)) for _ in range(3)]
    if abs(m8.det3(S))!=1: continue
    M=[[sum(S[k][i]*S[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    lam=max(sum(abs(M[i][j]) for j in range(3)) for i in range(3))
    for w in range(2,lam+3):
        A=[[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)]
        if not m8.posdef(A): continue
        VA=m8.n1(A)
        if len(VA)<2: continue
        tested+=1
        xs=[e for e in itertools.product(range(-1,2),repeat=3) if sum(t*t for t in e)==1 and m8.qf(M,e)==1]
        good=any(all(sum(e[i]*A[i][j]*z[j] for i in range(3) for j in range(3))==0 for z in VA) for e in xs)
        ok+=good
        if not good: print("COUNTER",M,w,VA)
print("tested",tested,"ok",ok)
