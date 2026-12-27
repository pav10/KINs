import sys
from wall4 import scan
u1,u2,U3lo,U3=map(int,sys.argv[1:5])
for u3 in range(U3lo,U3+1):
    mc,mh,nb,ns=scan(u1,u2,u3); print(u1,u2,u3,"closed",mc,"half",mh,"n7",nb,"nonsplit",ns[:3],flush=True)
