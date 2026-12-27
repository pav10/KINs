import random
from fractions import Fraction as Fr
from qa import *
random.seed(1)
shown=0
for trial in range(400):
    half = random.randint(0, 5)
    left = [random.randint(1, 7) for _ in range(half)]
    mid = [random.randint(1, 7)]
    P = left + mid + left[::-1]; n = len(P)
    h = matP(P)[0][0]
    if h == 1: continue
    t0 = t0_of(P)
    for k in range(3):
        t = t0 + k*h
        if t < 1: continue
        K, (h, g, g2, h2) = field_of(P, t)
        B = betas(K, P, n + 2); eps=B[n]
        m = (n-1)//2
        al = lambda j: B[2*j-1]; mu = lambda j: B[2*j]; u = lambda j: P[2*j]
        pts=[]
        for j in range(m+1):
            for q in range(u(j)+1):
                if (j, q) in [(0, 0), (m, u(m))]: continue
                if q == u(j) and j < m: continue
                pts.append(((j,q),K.add(al(j), K.sc(q, mu(j)))))
        x0=Fr(g,h); rD = [-2*x0 + Fr(2, h), -2*x0 - Fr(2, h)]
        info={}
        for jq,x in pts:
            c=Fr(x[0],x[1]); tau=-(c+x0)-Fr(1,h*h)/(c-x0)
            j,q=jq; info[jq]=((m-j,u(j)-q),tau)
        for ka in info:
            selfm = info[ka][0]==ka
            if (info[ka][1] in rD)!=selfm and shown<5:
                print("D-root",P,t,ka,info[ka],selfm); shown+=1
        ks=list(info)
        for a in range(len(ks)):
          for b in range(a+1,len(ks)):
            same=info[ks[a]][1]==info[ks[b]][1]
            if same!=(info[ks[a]][0]==ks[b]) and shown<10:
                print("pair",P,t,ks[a],ks[b],info[ks[a]],info[ks[b]]); shown+=1
