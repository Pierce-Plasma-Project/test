"""Wall-Sun-Sun: exact exclusions and small ranks.
z(p) = rank of apparition (least n with p | F_n).  p is a Wall-Sun-Sun prime  <=>  p^2 | F_z  <=>  p^2 | Phi^F_z (primitive part of F_z).
Cofactor rule: if Phi^F_z = F * G, gcd(F, G) = 1, p | F, then p is WSS <=> p^2 | F; so p is not WSS when F < p^2.
Aurifeuillian case: for odd n, L_(5n) = L_n * (5 F_n^2 - 5 F_n + 1) * (5 F_n^2 + 5 F_n + 1), which splits Phi^F_(10n) into two coprime pieces."""
import numpy as np, wf, math, sys, json
from odd_valuation import mu
NF = 3000; F = [0, 1]
for i in range(2, NF + 1): F.append(F[-1] + F[-2])
L = [2, 1]
for i in range(2, NF + 1): L.append(L[-1] + L[-2])
def prim(n):
    num = den = 1
    for d in range(1, n + 1):
        if n % d == 0:
            m = mu(n // d)
            if m == 1: num *= F[d]
            elif m == -1: den *= F[d]
    return num // den
def pieces(n):
    P = prim(n)
    if n % 20 == 10:
        k = n // 10; A = 5 * F[k] ** 2 - 5 * F[k] + 1; B = 5 * F[k] ** 2 + 5 * F[k] + 1
        assert L[5 * k] == L[k] * A * B
        g = math.gcd(P, A); h = math.gcd(P, B)
        if g * h == P and math.gcd(g, h) == 1: return [g, h]
        return None
    return [P]
if __name__ == '__main__':
    bad = [n for n in range(10, 3000, 20) if pieces(n) is None]
    print('Aurifeuillian split of the primitive part of F_n fails for n = 10 mod 20 below 3000:', bad)
    d = wf.load(); p = d['p'].astype(np.int64); idx = np.array(wf.feats('feat3.u32', 16)[:, 9]).astype(np.int64)
    eps = np.where((p % 5 == 1) | (p % 5 == 4), 1, -1); z = (p - eps) // idx
    cand = np.nonzero(z < 1500)[0]; old = new = 0; ex = []
    for j in cand.tolist():
        pp, zz = int(p[j]), int(z[j]); assert F[zz] % pp == 0
        P = prim(zz); pcs = pieces(zz); Fp = next(x for x in pcs if x % pp == 0)
        assert F[zz] % (pp * pp) != 0
        if P < pp * pp: old += 1
        elif Fp < pp * pp: new += 1; ex.append((pp, zz))
    print(f'primes 11 <= p < 1e9: excluded by primitive part of F_z < p^2: {old};  additionally by the Aurifeuillian piece: {new}   e.g. {ex[:8]}')
    print(f'share of primes with rank = 10 mod 20: {float((z % 20 == 10).mean()):.4f}')
    # small ranks: complete factorisation of the pieces
    import cypari2; pari = cypari2.Pari(); pari.allocatemem(2 * 10**9, silent=True)
    NMAX, TL = int(sys.argv[1]), int(sys.argv[2]); out = []
    for n in range(3, NMAX + 1):
        for Fp in pieces(n):
            if Fp == 1: continue
            try: f = pari(f'alarm({TL}, factor({Fp}))'); ok = f.type() == 't_MAT'
            except BaseException as e:
                if type(e).__name__ not in ('AlarmInterrupt', 'PariError'): raise
                ok = False
            if not ok: out.append(dict(n=n, status='unresolved')); continue
            pr = [int(x) for x in f[0]]; e = [int(x) for x in f[1]]; big = max(pr)
            out.append(dict(n=n, status='ok', top=big * big > Fp, repeated=[q for q, ee in zip(pr, e) if ee > 1 and n % q != 0 and q > 5]))
    json.dump(out, open('wss_factor.json', 'w')); ok = [r for r in out if r['status'] == 'ok']; un = sorted({r['n'] for r in out if r['status'] != 'ok'})
    print(f'pieces of the primitive part of F_n, n <= {NMAX}: {len(out)}; factored {len(ok)}; unresolved n: {un[:12]}{"..." if len(un) > 12 else ""} ({len(un)})')
    print('repeated primitive prime factors (would be Wall-Sun-Sun primes):', [(r['n'], r['repeated']) for r in ok if r['repeated']])
    print(f'largest prime factor exceeds the square root of its piece in {sum(r["top"] for r in ok)} of {len(ok)} ({sum(r["top"] for r in ok) / len(ok):.3f})')
    if un: print('every rank below', un[0], 'is completely factored')
