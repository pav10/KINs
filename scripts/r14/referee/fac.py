import json, time, cypari2
pari=cypari2.Pari(); pari.allocatemem(10**9)
recs=[json.loads(L) for fn in ("s2.jsonl","s3.jsonl") for L in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r14", {"s2.jsonl":"unimodular_s2.jsonl","s3.jsonl":"unimodular_s3.jsonl"}.get(fn, fn)))]
done=set()
for R in recs:
    if R['classes']!=2*R['s'] or R['D'] in done: continue
    done.add(R['D']); d=R['D']
    if len(str(d))<40: continue
    t1=time.time(); f=pari.factor(d)
    ps=[int(p) for p in f[0]]; es=[int(e) for e in f[1]]
    prod=1
    for p,e in zip(ps,es): prod*=p**e
    cert=all(bool(pari.isprime(p)) for p in ps)   # isprime = proven (APRCL/ECPP)
    print(R['s'],len(str(d)),prod==d,max(es),[len(str(p)) for p in ps],'proven primes:',cert,round(time.time()-t1,1),flush=True)
