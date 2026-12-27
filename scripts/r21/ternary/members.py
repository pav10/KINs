import sys
def sqf(n):
    d=2
    while d*d<=n:
        if n%(d*d)==0: return False
        d+=1 if d==2 else 2
    return True
def members(sh,amax,cnt=5,amin=1):
    b=list(sh)+list(sh[-2::-1])  # u1,u2,u3,u2,u1
    P,P1,Q,Q1=1,0,0,1
    for x in b: P,P1,Q,Q1=P*x+P1,P,Q*x+Q1,Q
    assert P1==Q
    out=[]
    for a0 in range(amin,amax):
        num=2*a0*Q+Q1
        if num%P: continue
        D=a0*a0+num//P
        if D%4 in (2,3) and sqf(D): out.append((a0,D))
        if len(out)>=cnt: break
    return P,Q,Q1,out
if __name__=="__main__":
    sh=tuple(map(int,sys.argv[1:4])); print(sh,members(sh,int(sys.argv[4]),int(sys.argv[5])))
