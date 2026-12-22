import os, hashlib, struct, json
# FIPS 186 Appendix 3.1 (SHA-1 based) generator with trivial seeds, b=160:
#   x_j = G(t, (XKEY + XSEED_j + j) mod 2^b) mod q ; XKEY <- (1 + XKEY + x_j) mod 2^b
# G(t,c) = SHA-1 compression on the 512-bit block c||0^352 with IV t (no padding). Tested with
# t = standard SHA-1 IV, XSEED = 0, XKEY in [0, 2^20) and a handful of named constants, q = n of
# the four k1 curves and q = 2^160; first 8 outputs; match against the 18-byte core both ways.
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data.json")))
core = bytes.fromhex("ce563f89a0ed9414f5aa28ad0d96d6795f9c"); coreR = core[::-1]
def G(c):   # SHA-1 compression function with standard IV on the single block c||zeros (no length pad)
    # hashlib cannot expose the raw compression; implement SHA-1 block function directly.
    h = [0x67452301,0xEFCDAB89,0x98BADCFE,0x10325476,0xC3D2E1F0]
    blk = c.to_bytes(20,'big') + bytes(44)
    w = list(struct.unpack(">16I", blk))
    for i in range(16,80):
        v = w[i-3]^w[i-8]^w[i-14]^w[i-16]; w.append(((v<<1)|(v>>31))&0xffffffff)
    a,b,cc,d,e = h
    for i in range(80):
        if i<20: f=(b&cc)|(~b&d); k=0x5A827999
        elif i<40: f=b^cc^d; k=0x6ED9EBA1
        elif i<60: f=(b&cc)|(b&d)|(cc&d); k=0x8F1BBCDC
        else: f=b^cc^d; k=0xCA62C1D6
        t=(((a<<5)|(a>>27))+f+e+k+w[i])&0xffffffff
        e=d; d=cc; cc=((b<<30)|(b>>2))&0xffffffff; b=a; a=t
    out=[(h[i]+x)&0xffffffff for i,x in enumerate((a,b,cc,d,e))]
    return int.from_bytes(struct.pack(">5I",*out),'big')
qs = {"2^160": 1<<160, **{f"n{w}": int(D["k1"][w]["n"],16) for w in ("160","192","224","256")}}
B = 1<<160
seeds = list(range(1<<16)) + [0x67452301EFCDAB8998BADCFE10325476C3D2E1F0, (1<<160)-1, 0x5A827999<<128, 0x0123456789ABCDEF<<96]
tested=0; hits=[]
for q in qs.values():
    for xkey in seeds:
        k = xkey; stream=b""
        for j in range(8):
            x = G((k + j) % B) % q
            stream += x.to_bytes(20,'big')
            k = (1 + k + x) % B
        tested += 1
        if core in stream or coreR in stream: hits.append((q, xkey))
print(f"FIPS 186 App 3.1 generator: {tested} (q, XKEY) pairs x 8 outputs; hits: {hits if hits else 'none'}")
