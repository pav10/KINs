import sys, pickle
from collections import Counter
for a in map(int,sys.argv[1:]):
    res=pickle.load(open(f'stats_{a}.pkl','rb'))
    h=Counter(); hr=Counter(); hc=Counter(); h2=Counter(); h0=Counter()
    for r in res:
        for st in r[6]:
            h[st[0]]+=1; hr[(st[1],st[0])]+=1; hc[st[3]]+=1; h0[st[2]]+=1
        h2[tuple(sorted((r[6][0][3],r[6][1][3])))]+=1
    print('a',a,'lattices',len(res),'N2',max(r[0] for r in res))
    print(' vectors per cone',sorted(h.items())); print(' (Zrank,#vec)',sorted(hr.items())); print(' classes per cone',sorted(hc.items())); print(' p=0 short vecs',sorted(h0.items())); print(' (cl cone, cl other cone)',sorted(h2.items()))
    best=max(max(st[0] for st in r[6]) for r in res)
    seen=set()
    for r in res:
        for st in r[6]:
            if st[0]==best and st[4] not in seen: seen.add(st[4]); print('  max config',st[:4],st[4],'detnorm',r[1])
