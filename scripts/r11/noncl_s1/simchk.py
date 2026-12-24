import sys
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from xmodel import similarities
from r4 import LAT, allX
name=sys.argv[1]
for m in map(int,sys.argv[2:]):
    Dl=m*m+4; D=Dl if m%2 else Dl//4
    G=LAT[name]
    sols=similarities(G,D)
    # Y = X-matrix of similarity: for D=1 mod 4: W=(Y+1)/2, omega=(1+sqrtD)/2, eps=(m-1)/2+omega -> X=W+(m-1)/2 ; D=2 mod 4: Y^2=D, eps=m/2+sqrtD -> X=Y+m/2
    cnt=0
    for Y in sols:
        if m%2: X=[[(Y[i][j]+(i==j))//2+((m-1)//2)*(i==j) for j in range(4)] for i in range(4)]
        else: X=[[Y[i][j]+(m//2)*(i==j) for j in range(4)] for i in range(4)]
        GX=[[sum(G[i][k]*X[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
        if all(GX[i][i]%2==0 for i in range(4)): cnt+=1
    print(name,m,D,'similarities',len(sols),'even',cnt,'r4',len(allX(G,m)))
