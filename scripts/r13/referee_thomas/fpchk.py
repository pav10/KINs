import numpy as np, aud
from aud import *
def fp(G,B):
    n=len(G); G=np.array(G,dtype=float); Lc=np.linalg.cholesky(G)  # G=L L^T ; norm = |L^T x|^2
    R=Lc.T; out=[]
    x=[0]*n
    def rec(i,rem):
        if i<0:
            if any(x): out.append(tuple(x)); return
            return
        s=sum(R[i][j]*x[j] for j in range(i+1,n))
        r=(rem+1e-9)**0.5
        lo=int(np.ceil((-r-s)/R[i][i])); hi=int(np.floor((r-s)/R[i][i]))
        for xi in range(lo,hi+1):
            x[i]=xi; y=(R[i][i]*xi+s)**2
            if y<=rem+1e-9: rec(i-1,rem-y)
        x[i]=0
    rec(n-1,B); return out
for a in (14,43):
    K,L,rec=lat_from_cert(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r11", f"cert{a}.json")); b=K.b
    P,Q,R=L.P,L.Q,L.R
    T0=[[a*P[i][j]+Q[i][j] for j in range(6)] for i in range(6)]
    T1=[[a*(-Q[i][j])+b*P[i][j]+a*b*Q[i][j]-R[i][j] for j in range(6)] for i in range(6)]
    for T in (T0,T1):
        B=4*a+6; v1=fp(T,B); v2=enum(T,B)
        s1={v if v>neg(v) else neg(v) for v in v1}; s2={v if v>neg(v) else neg(v) for v in v2}
        print(a,len(v1)//2,len(v2),s1==s2)
print('with LLL-reduced basis for own FP:')
for a in (14,26,43):
    K,L,rec=lat_from_cert(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r11", f"cert{a}.json")); b=K.b
    P,Q,R=L.P,L.Q,L.R
    T0=[[a*P[i][j]+Q[i][j] for j in range(6)] for i in range(6)]
    T1=[[a*(-Q[i][j])+b*P[i][j]+a*b*Q[i][j]-R[i][j] for j in range(6)] for i in range(6)]
    for T in (T0,T1):
        U=pari.qflllgram(pari.matrix(6,6,[x for r in T for x in r])); Um=[[int(U[i,j]) for j in range(6)] for i in range(6)]
        Tr=[[sum(Um[k][i]*T[k][l]*Um[l][j] for k in range(6) for l in range(6)) for j in range(6)] for i in range(6)]
        B=4*a+6; v1=fp(Tr,B); v1=[tuple(sum(Um[i][j]*v[j] for j in range(6)) for i in range(6)) for v in v1]; v2=enum(T,B)
        s1={v if v>neg(v) else neg(v) for v in v1}; s2={v if v>neg(v) else neg(v) for v in v2}
        print(a,len(v1)//2,len(v2),s1==s2)
