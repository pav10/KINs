import itertools, json, sys
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def T(A): return [list(r) for r in zip(*A)]
def auts(A, X):
    n=4
    roots=[v for v in itertools.product(range(-2,3),repeat=4) if sum(v[i]*A[i][j]*v[j] for i in range(4) for j in range(4))==A[0][0]]
    # basis images: vectors with norm A[j][j]
    def vecs(N): return [v for v in itertools.product(range(-3,4),repeat=4) if sum(v[i]*A[i][j]*v[j] for i in range(4) for j in range(4))==N]
    cand=[vecs(A[j][j]) for j in range(4)]
    out=[]
    def rec(j, cols):
        if j==4:
            g=T(cols)
            if mm(g,X)==mm(X,g): out.append(g)
            return
        for x in cand[j]:
            if all(sum(cols[i][a]*A[a][b]*x[b] for a in range(4) for b in range(4))==A[i][j] for i in range(j)):
                rec(j+1, cols+[x])
    rec(0,[])
    return out
for A, X in [([[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]], [[1, 0, -19, 1], [-18, 2, -20, 18], [-18, 1, -2, 0], [-17, 19, -19, -1]]),
             ([[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]], [[4, -9, 0, -6], [-16, -4, 6, -6], [-11, 11, -5, -15], [-11, 0, -9, 5]]),
             ([[2,-1,0,0],[-1,2,0,0],[0,0,2,-1],[0,0,-1,2]], [[2, -10, -18, 9], [-8, -2, -9, 18], [-18, 9, -2, -8], [-9, 18, -10, 2]])]:
    G = auts(A, X)
    print(len(G), [ (g, sum(g[i][i] for i in range(4))) for g in G])
