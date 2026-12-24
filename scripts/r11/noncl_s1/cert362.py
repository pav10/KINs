"""Exact certificate: D=362 (m=38, s=1): a non-classical binary O-lattice with 12 values on the unit edge in 12 distinct
square classes mod (K^x)^2.  Rebuilds the O-lattice from (D4, X) and evaluates with R9's exact edge_roots/classes_of."""
import sys, json
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from xmodel import certify
from lattice import edge_deltas
from rqf import same_square_class
import r4
m=int(sys.argv[1]) if len(sys.argv)>1 else 38
name=sys.argv[2] if len(sys.argv)>2 else 'D4'
D=(m*m+4)//4 if m%2==0 else m*m+4
r=r4.run(name,m); X=r['w']['X']; G=r4.LAT[name]
if m%2==0: Y=[[X[i][j]-(m//2)*(i==j) for j in range(4)] for i in range(4)]
else: Y=[[2*X[i][j]-m*(i==j) for j in range(4)] for i in range(4)]     # xmodel: W=(Y+1)/2, eps = (m-1)/2 + W
dl=edge_deltas(D); assert len(dl)==1
er,cl,Gk,basis=certify(D,G,Y,dl[0])
vals=er[0][0]
print(json.dumps(dict(D=D,m=m,lat=name,X=X,J=r['w']['J'],values=len(vals),rootpairs=er[0][1],classes=len(cl),
     vals=[str(v) for v in vals],G=[[str(x) for x in row] for row in Gk])))
