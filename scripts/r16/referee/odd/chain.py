import itertools, sys
def chains(P):
    n=len(P); c=n//2; val=lambda k: P[k-1] if 1<=k<=n else (10**9 if k==n+1 else None)
    ce=set(); blocks=0
    for L in range(2,n+1,2):
        b=P[L-1]
        for R in range(L+2,n+1,2):
            seg=[val(k) for k in range(L,R+1)]
            a=seg[1]
            if a%b: continue
            q=a//b; cc=int(round(q**0.5))
            if cc*cc!=q: continue
            if not all(seg[i]==(b if i%2==0 else a) for i in range(len(seg))): continue
            fl,fr=val(L-1),val(R+1)
            if fl is None or fr is None or not (fl>a and fr>a): continue
            blocks+=1
            for k in range(L-1,R+2,2):
                if 1<=k<=n-1: ce.add(k)
    return len(ce),blocks,c
best={}
n=int(sys.argv[1]); K=int(sys.argv[2])
for half in itertools.product(range(1,K+1),repeat=n//2):
    P=list(half)+list(half[::-1])
    ch,m,c=chains(P)
    if ch>0:
        key=m
        if ch>best.get(key,(0,))[0]: best[key]=(ch,P)
        if ch>c/2+2*m: print('VIOLATES c/2+2m',P,ch,m)
print(n,K,{m:(v[0],v[1]) for m,v in best.items()})
