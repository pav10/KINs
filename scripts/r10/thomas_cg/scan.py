import sys, json, subprocess
from multiprocessing import Pool
import cypari2; pari = cypari2.Pari()
def good(a):
    f = pari(f"x^3-{3*a+3}*x^2+{a*(2*a+3)}*x-1"); return pari.poldisc(f) == pari.nfdisc(f)
def run(a):
    cmd = ['python3', '-c', f"import json; from model import model; o=model({a}); o['n0max']=max(o.pop('n0_groups').values() or [0]); print(json.dumps(o))"]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=1200)
        return r.stdout.strip() or json.dumps(dict(a=a, err=r.stderr[-300:]))
    except subprocess.TimeoutExpired:
        return json.dumps(dict(a=a, err='timeout'))
if __name__ == '__main__':
    lo, hi, nw, fn = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    As = [a for a in range(lo, hi+1) if good(a)]
    with Pool(nw) as P, open(fn, 'a') as F:
        for line in P.imap(run, As):
            F.write(line+'\n'); F.flush()
