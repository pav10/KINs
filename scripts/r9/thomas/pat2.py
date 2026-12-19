import pickle
def rel(x,a):
    return str(x) if x<=2 else ('a%+d'%(x-a))
common=None
for a in (4,5):
    b=2*a+3; lab=[]
    for u in (1,2):
        for v in range(0,b-a):
            for w in range(v*a,(v+1)*a): lab.append((u,w-v*a,v))
    res=pickle.load(open(f'full7_{a}.pkl','rb'))
    pats=set()
    for r in res:
        if r[0]>=4:
            pats.add(tuple(sorted((u,rel(c,a),rel(v,a)) for (u,c,v) in (lab[x] for x in r[6])))) 
    print(a,len(pats))
    common=pats if common is None else common&pats
print(common)
