"""Check of the mod 13 rule for composite Fibonacci indices.
F_d mod 13 has period 28.  For squarefree n whose prime factors are all = 9 or 25 mod 28 (a of the first kind, b of the second),
the primitive part of F_n is a quadratic non-residue mod 13  iff  a != b (mod 3).
Result of the run recorded in HANDOFF.md: 42,278 indices below 3,000,000 tested, 39,188 certified, 0 mismatches."""
from fib_semiprime import mu
T = 28; f = [0, 1]
for i in range(2, T + 2): f.append((f[-1] + f[-2]) % 13)
assert f[T] == 0 and f[T + 1] == 1
def prim13(n):
    v = 1
    for d in range(1, n + 1):
        if n % d == 0:
            m = mu(n // d); x = f[d % T]
            if m == 1: v = v * x % 13
            elif m == -1: v = v * pow(x, 11, 13) % 13
    return v
def factor(n):
    r = []; q = 2
    while q * q <= n:
        while n % q == 0: r.append(q); n //= q
        q += 1
    if n > 1: r.append(n)
    return r
if __name__ == '__main__':
    tested = bad = cert = 0
    for n in range(3, 3000000, 2):
        if n % 28 not in (1, 9, 25): continue
        fs = factor(n)
        if len(set(fs)) != len(fs) or any(q % 28 not in (9, 25) for q in fs): continue
        a = sum(1 for q in fs if q % 28 == 9); b = len(fs) - a
        nonres = pow(prim13(n), 6, 13) == 12
        tested += 1; bad += nonres != ((a - b) % 3 != 0); cert += nonres
    print('indices tested:', tested, ' certified:', cert, ' rule mismatches:', bad)
