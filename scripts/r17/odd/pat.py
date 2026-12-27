import sys
from gen import G2
P=eval(sys.argv[1]); S,b,allres=G2(P,KU=0)
c=S['c']; print('c',c,'u',[e[2] for e in S['edges']])
allres.sort(key=lambda r:-r[0])
seen=set()
for nl,nu,j,X,hits in allres[:12]:
    pe=[0]*c
    for h in hits:
        if h[0]=='L':
            # a point may be a vertex shared by two edges; count per edge by membership
            pass
    # recount per edge: point (j,k) lies on edge j; vertex k=u_j also on edge j+1
    pts=set((h[1],h[2]) for h in hits if h[0]=='L')
    for (jj,k) in pts:
        pe[jj]+=1
        if k==S['edges'][jj][2] and jj+1<c: pe[jj+1]+=1
        if k==0 and jj>0: pe[jj-1]+=1
    print(nl,'frame edge',j,X,'per-edge',pe)
