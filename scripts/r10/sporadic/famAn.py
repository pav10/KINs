import sys,json,signal
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
from kappa_test import kappa_test
from scan_sq import cf
from sympy import factorint, divisors
class TO(Exception): pass
def h(*a): raise TO
signal.signal(signal.SIGALRM,h)
for q in range(2,8):
  for n in range(2,6):
    for A in divisors(q*q-1):
      T=A*A*q**(2*n)-q*q-1; num=T*T-4*q*q
      if num%(A*A): continue
      D=num//(A*A)
      if D>10**19: continue
      f=factorint(D)
      if any(e>1 for e in f.values()): continue
      us,Qs,Q0=cf(D)
      rec=dict(q=q,n=n,A=A,D=D,s=len(us))
      signal.alarm(120)
      try:
        r=kappa_test(D); rec.update(kappa=r['kappa'],eq=r['eq'],reason=r['reason'])
      except TO: rec['timeout']=True
      signal.alarm(0)
      print(json.dumps(rec),flush=True)
