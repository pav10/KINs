import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,json,glob
rows=[]
for f in glob.glob('out_part_a*.jsonl')+glob.glob('out_x*.jsonl'):
    for l in open(f):
        r=json.loads(l); rows.append((r['D'],r['u'],r['k'],r['S_nc'],(r['best'] or {}).get('per_edge'),(r['best'] or {}).get('roots'),r['sec']))
for r in sorted(rows): print(*r)
