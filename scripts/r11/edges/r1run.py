import sys,json,time
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from complete import complete_S
out=sys.argv[1]
for D in map(int,sys.argv[2:]):
    r=complete_S(D,free_too=False)
    open(out,'a').write(json.dumps(dict(D=D,S=r['S'],frames=r['frames'],lattices=r['lattices'],sec=r['sec'],best=r['best']))+'\n')
    print(D,r['S'],r['frames'],r['sec'],flush=True)
