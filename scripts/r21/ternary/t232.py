from pm2 import *
from pm import bf
import sys
for w in range(3,int(sys.argv[1])+1):
    def ok(M): return posdef([[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)])
    st={}
    for M in mats(1,w-1,ok):
        c,t,VM,VA=countB(w,M)
        if c<7 or t!=(2,3,2): continue
        A=[[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)]
        I=[[1 if i==j else 0 for j in range(3)] for i in range(3)]
        def g(V):
            a,b=V[0],V[1]; return bf(I,a,a)*bf(I,b,b)-bf(I,a,b)**2
        key=(det3(M)+det3(A)==w, g(VM[:2]), g(VA[:2]), blocksplit(M) is not None)
        st[key]=st.get(key,0)+1
    if st: print(w,st)
