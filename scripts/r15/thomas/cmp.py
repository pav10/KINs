import sys, json, dom, domx
def canon(r):
    d,a1,a1p,b1,a2,a2p,b2,g=[tuple(x) for x in r]
    return (d, frozenset([(a1,a1p,b1),(a2,a2p,b2)]) if (a1,a1p,b1)!=(a2,a2p,b2) else frozenset([(a1,a1p,b1)]), g)
for a in map(int,sys.argv[1:]):
    if not dom.good(a): continue
    dom.PAIRS.clear(); dom.enumerate_configs(a); O={canon(r) for r in dom.PAIRS}
    P,cf,st=domx.enumerate_pairs(a); X={canon(r) for r in P}
    new=X-O
    print(a,'orig',len(O),'exact',len(X),'orig-exact',len(O-X),'exact-orig',len(new),'selfpairs',sum(1 for k in new if len(k[1])==1))
    for k in list(new)[:3]: print('   ',k)
