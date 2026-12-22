import os
import random

def isPrime(n, rounds=32):
    if n < 2: return False
    smallPrimes = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
    for sp in smallPrimes:
        if n % sp == 0: return n == sp
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    bases = smallPrimes[:13] + [random.randrange(2, n-1) for _ in range(rounds)]
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n-1: continue
        ok = False
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: ok = True; break
        if not ok: return False
    return True

def legendre(a, p):
    a %= p
    if a == 0: return 0
    r = pow(a, (p-1)//2, p)
    return 1 if r == 1 else -1

def sqrtMod(a, p):
    a %= p
    if a == 0: return 0
    if legendre(a, p) != 1: return None
    if p % 4 == 3: return pow(a, (p+1)//4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while legendre(z, p) != -1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q+1)//2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2*t2 % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c = i, b*b % p
        t = t*c % p; r = r*b % p
    return r

class Curve:
    def __init__(self, name, p, a, b, n=None, h=1):
        self.name, self.p, self.a, self.b, self.n, self.h = name, p, a, b, n, h
    def onCurve(self, pt):
        if pt is None: return True
        x, y = pt
        return (y*y - (x*x*x + self.a*x + self.b)) % self.p == 0
    def add(self, p1, p2):
        if p1 is None: return p2
        if p2 is None: return p1
        p = self.p
        x1, y1 = p1; x2, y2 = p2
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if p1 == p2:
            lam = (3*x1*x1 + self.a) * pow(2*y1 % p, p-2, p) % p
        else:
            lam = (y2 - y1) * pow((x2 - x1) % p, p-2, p) % p
        x3 = (lam*lam - x1 - x2) % p
        y3 = (lam*(x1 - x3) - y1) % p
        return (x3, y3)
    def mul(self, k, pt):
        if k == 0 or pt is None: return None
        if k < 0: return self.mul(-k, (pt[0], (-pt[1]) % self.p))
        r, q = None, pt
        while k:
            if k & 1: r = self.add(r, q)
            q = self.add(q, q); k >>= 1
        return r
    def liftEven(self, x):
        """Return point with this x and even y, or None if not on curve."""
        rhs = (x*x*x + self.a*x + self.b) % self.p
        y = sqrtMod(rhs, self.p)
        if y is None: return None
        if y % 2 != 0: y = self.p - y
        return (x % self.p, y)
