"""C4 check: division-free base-2 Montgomery chain.  Start from the integer 2^(k-c) (the Montgomery image of 2^-c),
square with REDC and *halve* on 1-bits, so that no R mod p^2 / R^2 mod p^2 (a 128-bit division per prime) is ever needed.
Result is 2^(-(p-1)/2) mod p^2, which is +-1 exactly when 2^((p-1)/2) is."""
import sys
def test(p):
    N = p * p; k = N.bit_length() + 1; R = 1 << k; Ninv = (-pow(N, -1, R)) % R
    redc = lambda t: ((t + ((t * Ninv) % R) * N) >> k)            # < 2N, lazily reduced below
    E = (p - 1) // 2; n = E.bit_length(); j = 1
    while j < n and (E >> (n - j - 1)) <= k: j += 1
    c = E >> (n - j); x = 1 << (k - c)
    for i in range(n - j - 1, -1, -1):
        x = redc(x * x); x -= N if x >= N else 0
        if (E >> i) & 1: x = (x + N) >> 1 if x & 1 else x >> 1
    v = redc(x); v -= N if v >= N else 0
    return v == 1 or v == N - 1, v
ok = 0; hits = []
sieve = bytearray([1]) * 200000
for i in range(2, 200000):
    if sieve[i]:
        for j2 in range(i * i, 200000, i): sieve[j2] = 0
        if i > 40:
            h, v = test(i); assert v == pow(2, -((i - 1) // 2), i * i), i; ok += 1
            if h: hits.append(i)
for p in (2**61 - 1, 18446744073709551557, 6700417, 4294967291):
    h, v = test(p); assert v == pow(2, -((p - 1) // 2), p * p); ok += 1
print('verified', ok, 'primes; Wieferich hits:', hits)
