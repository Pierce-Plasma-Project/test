"""Which Lucas sequences U_n(P,Q) (U_0=0, U_1=1, U_n = P U_(n-1) - Q U_(n-2)) admit the 'not a square for prime index' argument?
For a modulus m in (8, 16, 3, 5, 7), U_n mod m is periodic with some period T.  If for a residue class r mod T (r coprime to T)
the value U_r mod m is a quadratic non-residue (and a unit), then U_q is not a square for every prime q = r mod T, so some prime
of rank q divides U_q to an odd power.  Report, per sequence, the proportion of primes q covered (classes r / phi(T))."""
import math
def is_nonsquare_unit(v, m):
    if math.gcd(v, m) != 1: return False
    return not any(x * x % m == v for x in range(m))
def cover(P, Q):
    best = (0.0, None)
    for m in (8, 16, 3, 5, 7, 24, 40):
        if math.gcd(Q, m) != 1: continue
        seq = [0, 1 % m]
        while True:
            seq.append((P * seq[-1] - Q * seq[-2]) % m)
            if seq[-2] == 0 and seq[-1] == 1 % m and len(seq) > 3: break
            if len(seq) > 5000: break
        T = len(seq) - 2
        units = [r for r in range(1, T + 1) if math.gcd(r, T) == 1]
        good = [r for r in units if is_nonsquare_unit(seq[r % T], m)]
        if units and len(good) / len(units) > best[0]: best = (len(good) / len(units), (m, T, good))
    return best
rows = [((1, -1), 'Fibonacci'), ((2, -1), 'Pell'), ((3, 2), '2^n - 1'), ((1, -2), 'Jacobsthal'), ((4, 3), '(3^n-1)/2'), ((3, -1), 'P=3,Q=-1'), ((4, 1), 'P=4,Q=1'), ((6, 5), '(5^n-1)/4'), ((7, 10), '(5^n-2^n)/3'), ((1, 1), 'period 6 (degenerate)'), ((5, 6), '3^n-2^n'), ((1, -3), 'P=1,Q=-3')]
for (P, Q), nm in rows:
    f, info = cover(P, Q)
    print(f'{nm:22s} U(P={P},Q={Q}): share of prime indices q with U_q provably not a square: {f:.3f}' + (f'   (mod {info[0]}, period {info[1]}, classes {info[2][:8]})' if info else ''))
