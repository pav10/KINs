import sys,json; sys.path.insert(0,'.')
from model2 import field
from checks import m0pred
from certify import certify
from model3 import run
from math import isqrt
done={json.loads(l)['D'] for l in open('m3_200k.jsonl')}
todo=[int(x) for x in open('todo200k.txt') if int(x) not in done]
for D in todo:
    f=field(D); u,k=f['u'],f['k']
    rec=None
    if m0pred(D,u,k):
        for x in range(1,u):
            a2=x*(u-x); a=isqrt(a2)
            if a*a==a2 and 2*x!=u:
                # m=0 witness: X1=[[x,a],[a,u-x]], C=I (L1 itself unimodular)
                X=[[x,a],[a,u-x]]
                if certify(D,X,1,[[1,0],[0,1]])==4:
                    rec=dict(D=D,u=u,k=k,S_model=4,wit=dict(X=X,d=1,C=[[1,0],[0,1]]),n3=None,sec=0,via='m0'); break
    if rec is None:
        f,best,wit,n3,n4=run(D); rec=dict(D=D,u=u,k=k,S_model=best,wit=wit,n3=n3,sec=None)
    print(json.dumps(rec)); open('m3_200k.jsonl','a').write(json.dumps(rec)+'\n')
