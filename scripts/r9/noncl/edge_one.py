import sys, time; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from edge_nc import edges, edge_max
D, Qt = int(sys.argv[1]), int(sys.argv[2])
es, s = edges(D)
done = set()
for (nu, mu, u) in es:
    Q = abs(int(mu.norm()))
    if Q != Qt or (u in done): continue
    done.add(u)
    t0 = time.time()
    bm, ex, pts, dl = edge_max(D, nu, mu, u)
    print(D, 's', s, 'Q', Q, 'u', u, 'max values', bm, 'ex', ex and (ex[0], ex[1], str(ex[2]), sorted({c[0] for c in ex[3]})), round(time.time()-t0), flush=True)
