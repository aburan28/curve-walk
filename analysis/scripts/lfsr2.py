import os
import json
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data.json")))
T166 = int(D["T166"],16); B = int(D["B"],16); xH192 = int(D["k1"]["192"]["Hx"],16)

# --- linear complexity PROFILE over GF(2): an "almost-LFSR" (short register + a few flips) shows as a
#     long plateau followed by one big jump. Random: profile hugs n/2, jumps every ~2 bits.
def profile(bits):
    n = len(bits); c=[0]*n; b=[0]*n; c[0]=b[0]=1; L=0; m=-1; prof=[]
    for i in range(n):
        d = bits[i]
        for j in range(1,L+1): d ^= c[j]&bits[i-j]
        if d:
            t=c[:]
            for j in range(n-i+m):
                if j+i-m<n: c[j+i-m]^=b[j]
            if 2*L<=i: L,m,b=i+1-L,i,t
        prof.append(L)
    return prof
print("=== GF(2) linear-complexity profile: largest jump and largest plateau (random: jump<=~log2 n, plateau short) ===")
for nm,v,n in (("T166",T166,166),("B",B,152),("x(H192)",xH192,187)):
    for lab,bits in (("lsb-first",[(v>>i)&1 for i in range(n)]),("msb-first",[(v>>(n-1-i))&1 for i in range(n)])):
        pr = profile(bits)
        jumps=[pr[i]-pr[i-1] for i in range(1,n)]
        plateau=0; best=0
        for j in jumps:
            plateau = plateau+1 if j==0 else 0; best=max(best,plateau)
        print(f"  {nm:8s} {lab:9s} final L={pr[-1]:3d}  max jump={max(jumps):2d}  longest plateau={best:2d} bits  "
              f"max |L - i/2| = {max(abs(pr[i]-(i+1)/2) for i in range(n)):.1f}")

# --- BM over GF(2^8): byte-oriented LFSR (e.g. a GF(256) register as in some 1990s stream ciphers)
def gfMul(a,b,poly):
    r=0
    while b:
        if b&1: r^=a
        a<<=1
        if a&0x100: a^=poly
        b>>=1
    return r
def gfInv(a,poly):
    for x in range(1,256):
        if gfMul(a,x,poly)==1: return x
def bm256(s,poly):
    n=len(s); C=[1]+[0]*n; Bp=[1]+[0]*n; L=0; m=1; b=1
    for i in range(n):
        d=s[i]
        for j in range(1,L+1): d^=gfMul(C[j],s[i-j],poly)
        if d==0: m+=1; continue
        T=C[:]; coef=gfMul(d,gfInv(b,poly),poly)
        for j in range(n+1-m): C[j+m]^=gfMul(coef,Bp[j],poly)
        if 2*L<=i: L=i+1-L; Bp=T; b=d; m=1
        else: m+=1
    return L
print("\n=== BM over GF(2^8) (byte LFSR), both reduction polynomials, both byte orders. Random: L ~ n/2 ===")
for nm,v,nb in (("T166",T166,21),("B",B,19),("x(H192)",xH192,24)):
    bs=list(v.to_bytes(nb,'big'))
    for poly,pn in ((0x11b,"0x11b"),(0x11d,"0x11d")):
        print(f"  {nm:8s} poly {pn}: L(big)={bm256(bs,poly):2d}  L(little)={bm256(bs[::-1],poly):2d}  (n={nb}, n/2={nb/2})")
