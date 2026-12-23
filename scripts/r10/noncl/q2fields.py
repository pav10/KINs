import sys, math
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from edge_nc import edges
Qt=int(sys.argv[1]); umin=int(sys.argv[2]); N=int(sys.argv[3])
for D in range(2,N):
    if any(D%(p*p)==0 for p in range(2,int(D**.5)+1)) : continue
    es,s=edges(D)
    L=[(u,str(mu)) for nu,mu,u in es if abs(int(mu.norm()))==Qt and u>=umin]
    if L: print(D, s, L)
