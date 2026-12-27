import sys,time; sys.path.insert(0,'.')
from cert import certify, lucas
F=lucas(70)
m=int(sys.argv[1]); cs=[int(x) for x in sys.argv[2].split(',')]
for c1 in cs:
    v=F[m];u=F[m-1];n=v*(c1*v-u); t=time.time()
    o=certify(n,c1,u,v,K=70,verbose=True); print('m',m,'c1',c1,'time',round(time.time()-t,1),flush=True)
    if o['M'] and o['classes']>23: break
