import sys, itertools
from pm import *
W0,W1=int(sys.argv[1]),int(sys.argv[2])
E=[(1,0,0),(0,1,0),(0,0,1)]
def canon(v):
    for t in v:
        if t!=0: return v if t>0 else tuple(-x for x in v)
def blocksplit(M):
    for i in range(3):
        if all(M[i][j]==0 for j in range(3) if j!=i): return i
    return None
for w in range(W0,W1+1):
    tot=0; res={}
    for d1 in range(1,w):
     for d2 in range(d1,w):
      for d3 in range(d2,w):
        b12=min(int((d1*d2)**.5),int(((w-d1)*(w-d2))**.5))+1
        b13=min(int((d1*d3)**.5),int(((w-d1)*(w-d3))**.5))+1
        b23=min(int((d2*d3)**.5),int(((w-d2)*(w-d3))**.5))+1
        for m12 in range(0,b12+1):
         for m13 in range(0,b13+1):
          for m23 in range(-b23,b23+1):
            M=[[d1,m12,m13],[m12,d2,m23],[m13,m23,d3]]
            if not posdef(M): continue
            A=[[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)]
            if not posdef(A): continue
            VM=n1(M); VA=n1(A)
            if len(VM)+len(VA)<4: continue
            pts=set(E)|set(canon(v) for v in VM)|set(canon(v) for v in VA)
            if len(pts)<7: continue
            tot+=1
            i=blocksplit(M)
            sh=len([v for v in VM if canon(v) in E])
            typ=(len(VM),3,len(VA),sh)
            chain=None
            if i is not None:
                lam=M[i][i]; chain=(det3(M)==lam and det3(A)==w-lam)
            key=(typ,i is not None,chain)
            res[key]=res.get(key,0)+1
            if i is None or len(pts)>7: print("NONSPLIT/8",w,M,VM,VA,flush=True)
    print("w",w,"7+configs",tot,sorted(res.items()),flush=True)
