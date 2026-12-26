"""D3 instances: cert_sum.py D a i,m[,e] ...  (e: block eps*M_X)"""
import sys
from aud import *
from sympy import factorint
D, a = int(sys.argv[1]), int(sys.argv[2])
f = factorint(D); print("D", D, "squarefree", all(e == 1 for e in f.values()))
th, cf, eps, edges = sail(D); s = len(cf); print("cf", cf, "s", s)
al, mu = edges[1][0], edges[1][1]; allv = []; pt = [0]*s
for spec in sys.argv[3:]:
    p = spec.split(','); i, m = int(p[0]), int(p[1]); tw = eps if len(p) > 2 else K(1)
    G = [[tw*(al + i*mu), tw*(m*mu)], [tw*(m*mu), tw*(al + (a-i)*mu)]]
    assert leading_minors_totpos(G)[0]
    per = enumerate_values(G, zbasis(free_gens(th, 2), th, 2), edges, th)
    v = [x for q in per for x in q]; allv += v; pt = [x+len(q) for x, q in zip(pt, per)]
    print(spec, [len(q) for q in per], len(classes(v)))
print("sum per-edge", pt, "classes", len(classes(allv)))
