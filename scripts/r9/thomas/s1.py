import sys, json, time
sys.path.insert(0,__import__('os').environ.get('SAILS_PATH', __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', '..', 'sails')))
from sails.compute import compute_field
for a in [int(x) for x in sys.argv[1:]]:
    b=2*a+3; t0=time.time()
    res=compute_field([-1,a*b,-(a+b),1],label=f"T{a}",tp_only=True)
    rec=res.record()
    json.dump(rec,open(f"sail_{a}.json","w"))
    o=rec['orthants'][0]
    print(a, 'idx', rec.get('order'), 'zk', rec['integral_basis'], 'tpfu', rec['tpfu'], 'ninde', o['num_indecomposables'], 'nfac', o['num_facets'], 'ds', sorted(F['d'] for F in o['facets']), 'npts', [len(F['lattice_points']) for F in o['facets']], round(time.time()-t0,1), flush=True)
