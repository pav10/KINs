import sys
from wall2 import scan
u1,u2,U3=map(int,sys.argv[1:4])
for u3 in range(1,U3+1):
    m,nb,ns=scan(u1,u2,u3); print(u1,u2,u3,"m",m,"n7",nb,"nonsplit",ns[:3],flush=True)
