import os as _os
import sys,json; sys.path.insert(0,'.')
import cert_aud
for L in open(_os.path.dirname(_os.path.abspath(__file__))+"/../../limsup/"+'certs.jsonl'):
    d=json.loads(L)
    out=[]
    for g2 in (False,True):
        cert_aud.GEN2=g2
        r=cert_aud.certify(d['U'],d['a'],d['r'],1,3,d['t'],check_sf=(len(d['D'])<45))
        out.append(r)
    r0,r1=out
    print(d['s'],d['m'],'sf',r1.get('squarefree'),'G11|m-coprime',r1['G11_prime_to_m'],'unimod(w1 only)',r0['unimodular'],'unimod(w1,w2)',r1['unimodular'],
          'classical',r1['classical'],'perEdge',set(r1['enum_per_edge']),'classes',r1['classes'],'2s',2*d['s'],'claim',d['classes'],flush=True)
