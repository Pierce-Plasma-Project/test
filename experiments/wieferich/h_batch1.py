"""Batch 1: hypotheses that need only p (digits, binary/2-adic shape, position, neighbours)."""
import numpy as np, wf
d = wf.load(); p = d['p'].astype(np.int64); near, pi = wf.nearmiss(d['p'], d['q2'])
R = lambda *a, **k: wf.run(*a, near=near, pi=pi, **k)
N = len(p)

# H00 calibration: whole sample, and 20 equal slices in p
R('H00', 'calibration: all primes / 20 slices of p', 'Sanity check of the null model: overall near-miss count and 20 consecutive blocks of primes.',
  [('all', np.zeros(N, np.int64)), ('slice', np.arange(N) * 20 // N)], cost='-')

def digsum(x, b):
    s = np.zeros(len(x), np.int64); x = x.copy()
    while x.any(): s += x % b; x //= b
    return s
R('H01', 'base-3 digit sum of p', 'Cell = sum of ternary digits of p.', [('s', digsum(p, 3))], cost='O(log p)')
R('H02', 'base-10 digit sum of p', 'Cell = sum of decimal digits of p.', [('s', digsum(p, 10))], cost='O(log p)')
R('H03', 'base-5 digit sum of p', 'Cell = sum of base-5 digits of p.', [('s', digsum(p, 5))], cost='O(log p)')
R('H04', 'base-7 and base-11 digit sums of p', 'Cells = digit sum in base 7; digit sum in base 11.', [('b7s', digsum(p, 7)), ('b11s', digsum(p, 11))], cost='O(log p)')

lg = np.log2(p.astype(np.float64)); fr = lg - np.floor(lg)
R('H05', 'position of p inside its binade', 'Cell = floor(64*frac(log2 p)): closeness of p to a power of two from above/below.', [('bin', (fr * 64).astype(np.int64))], cost='O(1)')
cl = []
for k in range(20, 30):
    c = ((p >> k) & 1); c[p < (1 << (k + 1))] = -1; cl.append((f'bit{k}=', c))
R('H06', 'high bits 20..29 of p', 'Cell = value of bit k of p (primes with p >= 2^(k+1) only), k = 20..29.', cl, cost='O(1)')

def longest_run(x, bit):
    best = np.zeros(len(x), np.int64); cur = np.zeros(len(x), np.int64); nb = np.floor(np.log2(x)).astype(np.int64) + 1
    for k in range(31):
        b = ((x >> k) & 1) == bit; b &= (k < nb)
        cur = np.where(b, cur + 1, 0); best = np.maximum(best, cur)
    return best
R('H07', 'longest run of 1s in binary p', 'Cell = length of the longest block of consecutive 1 bits.', [('r', longest_run(p, 1))], cost='O(1)')
R('H08', 'longest run of 0s in binary p', 'Cell = length of the longest block of consecutive 0 bits.', [('r', longest_run(p, 0))], cost='O(1)')
pc = lambda x: np.bitwise_count(x.astype(np.uint64)).astype(np.int64)
R('H09', 'popcount of 3p', 'Cell = binary weight of 3p.', [('w', pc(3 * p))], cost='O(1)')
R('H10', 'popcount of p^2', 'Cell = binary weight of p^2 (2-adic expansion of the modulus actually used).', [('w', pc(p * p))], cost='O(1)')
def rev(x, b):
    r = np.zeros(len(x), np.int64); x = x.copy()
    while x.any(): r = r * b + x % b; x //= b
    return r
R('H11', 'palindromic p in base 2 / base 10 / base 3', 'Cell 1 = p is a palindrome in the given base (cell 0 = not).',
  [('bin_pal', (rev(p, 2) == p).astype(np.int64)), ('dec_pal', (rev(p, 10) == p).astype(np.int64)), ('ter_pal', (rev(p, 3) == p).astype(np.int64))], cost='O(log p)')
# 2-adic inverse of p
x = p.astype(np.uint64); inv = x.copy()
for _ in range(5): inv = (inv * (np.uint64(2) - x * inv)) & np.uint64(0xFFFFFFFF)
assert ((inv * x) & np.uint64(0xFFFFFFFF) == 1).all()
R('H12', 'popcount of p^-1 mod 2^32', 'Cell = binary weight of the 2-adic inverse of p truncated to 32 bits.', [('w', pc(inv))], cost='O(1)')
R('H13', 'bits 20..31 of p^-1 mod 2^32', 'Cell = value of bit k of the 2-adic inverse of p, k = 20..31.', [(f'bit{k}=', ((inv >> np.uint64(k)) & np.uint64(1)).astype(np.int64)) for k in range(20, 32)], cost='O(1)')
R('H14', 'number of bit transitions in binary p', 'Cell = popcount(p xor p>>1).', [('t', pc(p ^ (p >> 1)))], cost='O(1)')
# NAF weight
def nafw(x):
    w = np.zeros(len(x), np.int64); x = x.copy()
    while x.any():
        odd = (x & 1) == 1; dgt = np.where(odd, 2 - (x & 3), 0); w += odd; x = (x - dgt) >> 1
    return w
R('H15', 'NAF (signed binary) weight of p', 'Cell = number of nonzero digits in the non-adjacent form of p; low weight = p is a short sum of +-2^k.', [('w', nafw(p))], cost='O(log p)')
sq = np.sqrt(p.astype(np.float64)); isq = np.floor(sq).astype(np.int64)
R('H16', 'fractional part of sqrt(p)', 'Cell = floor(50*frac(sqrt p)).', [('bin', ((sq - isq) * 50).astype(np.int64))], cost='O(1)')
cb = np.cbrt(p.astype(np.float64))
R('H17', 'fractional part of cbrt(p)', 'Cell = floor(50*frac(p^(1/3))).', [('bin', ((cb - np.floor(cb)) * 50).astype(np.int64))], cost='O(1)')
k = p - isq * isq; c = np.where((k >= 2) & (k <= 40), k, -1)
k2 = (isq + 1) ** 2 - p; c2 = np.where(k2 <= 40, k2, -1)
R('H18', 'p = n^2 + k or n^2 - k with small k', 'Cell = k for p = n^2+k (2<=k<=40) and for p = n^2-k (k<=40); k=1 (x^2+1) was already ruled out.', [('plus', c), ('minus', c2)], cost='O(1)', minexp=20)
# Zeckendorf
F = [1, 2]
while F[-1] < 2 * 10**9: F.append(F[-1] + F[-2])
zx = p.copy(); zw = np.zeros(N, np.int64)
for f in reversed(F):
    m = zx >= f; zx -= np.where(m, f, 0); zw += m
R('H19', 'Zeckendorf weight of p', 'Cell = number of Fibonacci numbers in the Zeckendorf representation of p.', [('w', zw)], cost='O(log p)')
# factorial base digit sum
fx = p.copy(); fs = np.zeros(N, np.int64); b = 2
while fx.any(): fs += fx % b; fx //= b; b += 1
R('H20', 'factorial-base digit sum of p', 'Cell = digit sum of p in the factorial number system.', [('s', fs)], cost='O(log p)')
# large prime moduli: one chi-square per modulus converted to z
import math
def primes(a, b): return [n for n in range(a, b) if all(n % d for d in range(2, int(n**0.5) + 1))]
cells = []
for m in primes(521, 1100):
    cs = wf.cell_stats(p % m, near, pi, minexp=20)
    chi = sum(t[4] ** 2 for t in cs); df = len(cs)
    z = ((chi / df) ** (1 / 3) - (1 - 2 / (9 * df))) / math.sqrt(2 / (9 * df))      # Wilson-Hilferty
    cells.append((f'mod{m}', sum(t[1] for t in cs), sum(t[2] for t in cs), sum(t[3] for t in cs), z))
wf.record('H21', 'residue classes mod primes 521..1097', 'One chi-square over residue classes per prime modulus m (521 <= m < 1100), converted to a z-score (Wilson-Hilferty). Positive z = heterogeneity. Extends the ruled-out 3..512 range.', cells, cost='O(1)', note='z is a heterogeneity statistic, not a signed deficit')
# H22-H27 (neighbouring primes) are in h_batch1b.py
