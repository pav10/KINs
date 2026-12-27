import itertools, json
from gen import G2
res=[]
words=[]
for L in range(1,5):
    for W in itertools.product(range(1,6),repeat=L):
        words.append(list(W))
best={}
for W in words:
    for k in range(1,6):
        for core in ([],[7],[1],[3,3],[9]):
            half=W*k+core
            P=half+half[::-1]
            if len(P)>30: continue
            try: S,b,_=G2(P,KU=0)
            except AssertionError: continue
            ex=b[0]-S['c']
            key=S['c']
            if key not in best or ex>best[key][0]:
                best[key]=(ex,P,b)
for c,v in sorted(best.items()): print(c,v)
