import sys
sys.path.insert(0,'.')
from edgemodel import run, field
from fields import sqf, per
from indec import cf_list
for u in (6,14,17,26,29,38):
    t=u*u+u-1; Dl=t*t+4*u
    D=Dl if Dl%4==1 else Dl//4
    print(u,D,'sqfree',sqf(D), 'period', per(D) if sqf(D) else None, cf_list(D,6)[0][:5] if sqf(D) else None, flush=True)
    if sqf(D) and per(D)==4 and u<=17:
        r,st=run(D); print('   S2',r['S2'],r['wit']['X'],r['wit']['C'],r['wit']['k'],r['nlat'],flush=True)
