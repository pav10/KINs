# finite residue proofs for D_r = (F_N-3)^2 + 4F_{N-2} - 4, N = 2r+6 (unimodular (2,1,1) member)
# (a) 3∤r: t=F_N-3 even and D' = D/4 ≡ 0 mod 8 ; (b) r ≡ 3 mod 12 : 9 | D ; (c) 3|r, r≢3 mod 12: 9∤D, D odd
def fibmod(n,M):
    a,b=0,1
    for _ in range(n): a,b=b,(a+b)%M
    return a
M=64*9  # work mod 576: Pisano(64)=96, Pisano(9)=24 -> period divides 96
P=96
res={}
for N in range(6, 6+2*P, 2):   # N even, covers all residues mod 2P? N mod 96 suffices
    r=(N-6)//2
    FN=fibmod(N,M); FN2=fibmod(N-2,M)
    D=((FN-3)**2+4*FN2-4)%M
    if r%3:
        assert (FN-3)%2==0 and D%32==0, (r,D)   # D = 4D', D' ≡ 0 mod 8
    if r%12==3: assert D%9==0
    if r%3==0 and r%12!=3: assert D%9!=0 and D%2==1
print('residue checks passed over N mod', 2*P)
