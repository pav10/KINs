from gen import *
import pickle,sys
D,d,G=setup(30,29,0,707221,28); eps=d['eps']; m=28; u=eps*eps
g1=G(5); g2=[[eps*x for x in row] for row in G(5)]
exec(open('t7.py').read().split("print(len(pts))")[0].split("g1=G(5)")[0].replace("fac=float(sys.argv[1]); i2=int(sys.argv[2])","fac=4; i2=5"))
X=m**8; V1={};V2={}
for x in pts:
    kap=x.conj(); cap=int(4*(x.norm()*X)**0.5)+1
    for V,g in ((V1,g1),(V2,g2)):
        for val,vs in tvecs(D,g,kap,cap).items():
            if val.norm()<=X: V.setdefault(val,set()).update(vs)
pickle.dump((V1,V2),open('V12.pkl','wb'))
