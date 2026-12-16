import sys, json
sys.path.insert(0, __import__('os').environ.get('SAILS_PATH', __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', '..', 'sails')))
from sails.compute import compute_field
for l in open(__import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'data', 'r7_thomas.jsonl')):
    d = json.loads(l); a, b = d["a"], d["b"]
    if a > 11: break
    res = compute_field([-1, a*b, -(a+b), 1], tp_only=True)
    Fs = list(res.orthants[0].facets.values())
    import collections
    print(a, b, "t(data)", d.get("t_sails"), "facets", len(Fs), "rmax", max(F.d for F in Fs),
          "r-hist", sorted(collections.Counter(F.d for F in Fs).items()), "iota", len(res.orthants[0].indecomposables), flush=True)
