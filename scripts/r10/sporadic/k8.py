import sys,json
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
from kappa_test import kappa_test
from scan_sq import cf
for k in map(int,sys.argv[1:]):
    c=4**k-5; D=c*c-16
    us,Qs,Q0=cf(D); print(k,D,'s',len(us),us,[x//Q0 for x in Qs][1::2],flush=True)
    r=kappa_test(D); print({x:r[x] for x in r if x!='per_edge'},flush=True)
