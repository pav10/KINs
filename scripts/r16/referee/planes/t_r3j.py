import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, json, gzip
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from aud import *
fn = sys.argv[1]; d = json.load(gzip.open(fn) if fn.endswith('gz') else open(fn)); D = int(d['D'])
qq = lambda c: QF(D, F(c[0]), F(c[1]))
G = [[qq(c) for c in r] for r in d['gram']]; zb = [[qq(c) for c in r] for r in d['zbasis']]
f = Fld(D); L = Lat(f, G, zb).enum()
Ps = planes(L)
print('D', D, 'orbits', len(L.V), 'classes', L.ncls, 'planes with >=3 value orbits', len(Ps), 'max j', max([P['j'] for P in Ps], default=2),
      'max classes', max([P['classes'] for P in Ps], default=2))
