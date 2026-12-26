import sys, random
from eu2 import analyze
from collections import Counter
random.seed(5)
cu=Counter(); ch=Counter(); cx=Counter()
for t in range(1500):
    h0=random.randint(1,5); half=[random.randint(1,random.choice([3,6,12])) for _ in range(h0)]
    P=half+half[::-1]
    c,m,res=analyze(P); m=m[0]
    for j,X,exc,U,he,G,Nl in res:
        for k in range(c+1):
            if U[k]: cu[k-m]+=1
        for i in range(c):
            if he[i]: ch[i-m]+=1
        cx[len(exc)]+=1
        if len(exc)>1: print(P,j,X,exc)
print('units k-m',sorted(cu.items()))
print('hit edges i-m',sorted(ch.items()))
print('X',cx)
