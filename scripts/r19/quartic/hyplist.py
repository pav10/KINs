import sys
sys.argv=[sys.argv[0]]
exec(open('hyp.py').read().split('def check')[0])
for m in range(11,100,2):
    if m%3==0: continue
    F=fib(m+3); v=F[m]; t=1; j=0
    while not hyp(m,t)[0]: t+=4*v; j+=1
    print(m, 't=',t,'(j=%d)'%j)
