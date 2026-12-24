import json,sys
viol=0; tot=0
rows=[]
for l in open(sys.argv[1]):
    r=json.loads(l); Q=r['Q']; sig=r['sig']; s=r['s']
    S=0;S2=0;S1=0;max2=0;max2n={}
    for p in r['pats']:
        n,k,v,ssq=p['n'],p['k'],p['v'],p['ssq']; tot+=p['cnt']
        S=max(S,ssq)
        if max(k)>=2: S2=max(S2,ssq)
        else: S1=max(S1,ssq)
        for e in range(s):
            if Q[e]>1 and k[e]>=2:
                f=sig[e]
                # Theorem A: k[f] = #norm-1 pairs of G0, det G0 = n
                ok = (k[f]<=2) and ((k[f]==2)==(n==1))
                if not ok: viol+=1; print('VIOL',r['D'],p)
            if Q[e]==1 and k[e]==4 and n!=1: viol+=1; print('VIOL4',r['D'],p)
        n2=sum(1 for e in range(s) if k[e]>=2 and Q[e]>1)
        n2v=sum(1 for e in range(s) if v[e]>=2 and Q[e]>1)
        key='uni' if n==1 else 'non'
        max2n[key]=max(max2n.get(key,0),n2v)
        # bound check non-unimodular
    rows.append((r['D'],s,S,S2,S1,max2n.get('uni',0),max2n.get('non',0)))
print('lattices',tot,'violations',viol)
print('D s S S2 S1 max#2val-edges(unimod) (non-unimod)')
for x in sorted(rows): print(*x)
