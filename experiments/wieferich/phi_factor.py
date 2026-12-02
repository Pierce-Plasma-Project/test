"""Direction 2 data: how often does the proved exclusion apply 'at the top' of Phi_n(2)?
For each n, split Phi_n(2) into its known coprime pieces (the Aurifeuillian L_n, M_n when n = 4 mod 8, else Phi_n(2) itself),
factor each piece completely (PARI, time limit per piece), and record
  - whether the piece is squarefree           (a repeated prime factor would be a Wieferich prime of order n);
  - whether its largest prime factor P has P^2 > piece   (then P is non-Wieferich by the cofactor rule, with no test of P needed).
If the second property holds for infinitely many n, there are infinitely many non-Wieferich primes, unconditionally."""
import math, json, sys, cypari2
from exact_exclusion import phi2
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9, silent=True)
NMAX = int(sys.argv[1]); TL = int(sys.argv[2]); out = []
for n in range(2, NMAX + 1):
    P = phi2(n)
    if n % 8 == 4:
        m = n // 4; A = 2 ** m - 2 ** ((m + 1) // 2) + 1; pcs = [math.gcd(P, A), P // math.gcd(P, A)]
    else: pcs = [P]
    for F in pcs:
        if F == 1: continue
        try: f = pari(f'alarm({TL}, factor({F}))'); ok = f.type() == 't_MAT'
        except BaseException as e:
            if type(e).__name__ not in ('AlarmInterrupt', 'PariError'): raise
            ok = False
        if not ok: out.append(dict(n=n, bits=F.bit_length(), status='unresolved')); continue
        pr = [int(x) for x in f[0]]; ex = [int(x) for x in f[1]]; big = max(pr)
        out.append(dict(n=n, bits=F.bit_length(), status='ok', squarefree=all(e == 1 for e in ex), top=big * big > F, topbits=big.bit_length(), nf=len(pr),
                        repeated=[q for q, e in zip(pr, ex) if e > 1]))
    if n % 50 == 0: print(n, len(out), sum(1 for r in out if r['status'] != 'ok'), flush=True)
json.dump(out, open('phi_factor.json', 'w'))
ok = [r for r in out if r['status'] == 'ok']
print(f'pieces: {len(out)}  fully factored: {len(ok)}  unresolved: {len(out) - len(ok)}')
print('repeated prime factors found:', sorted({(r["n"], q) for r in ok for q in r['repeated']}))
for lo, hi in ((2, 100), (101, 200), (201, 300), (301, 400), (401, 10**9)):
    s = [r for r in ok if lo <= r['n'] <= hi]; u = [r for r in out if lo <= r['n'] <= hi and r['status'] != 'ok']
    if s or u: print(f'  n in [{lo},{min(hi, NMAX)}]: factored {len(s)}, largest prime factor exceeds sqrt in {sum(r["top"] for r in s)} ({sum(r["top"] for r in s) / max(1, len(s)):.3f}), unresolved {len(u)}')
print('proved non-Wieferich primes above 2^64 obtained this way:', sum(1 for r in ok if r['top'] and r['topbits'] > 64))
