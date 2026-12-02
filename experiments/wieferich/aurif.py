"""Direction 1: sharpening the proved exclusion with coprime factorisations of Phi_d(2).

Cofactor rule.  If Phi_d(2) = F * G with gcd(F, G) = 1 and p | F (d = ord_p(2)), then p is Wieferich <=> p^2 | F.
So p is NOT Wieferich whenever F < p^2.  With F = Phi_d(2) this is the rule of exact_exclusion.py.

Aurifeuillian case.  For d = 4m, m odd:  2^(2m) + 1 = A_m * B_m,  A_m = 2^m - 2^((m+1)/2) + 1,  B_m = 2^m + 2^((m+1)/2) + 1,
which induces Phi_d(2) = L_d * M_d with L_d = gcd(Phi_d(2), A_m), M_d = gcd(Phi_d(2), B_m), coprime, each about sqrt(Phi_d(2)).
For such d the exclusion threshold drops from Phi_d(2) < p^2 to (roughly) Phi_d(2) < p^4."""
import numpy as np, wf, math
from exact_exclusion import phi2
def LM(d):
    m = d // 4; assert d % 8 == 4
    P = phi2(d); A = 2 ** m - 2 ** ((m + 1) // 2) + 1; B = 2 ** m + 2 ** ((m + 1) // 2) + 1
    return P, math.gcd(P, A), math.gcd(P, B)
if __name__ == '__main__':
    for d in range(4, 3000, 8):
        P, L, M = LM(d); assert L * M == P and math.gcd(L, M) == 1, d
    print('\nPhi_d(2) = L_d * M_d with gcd 1 verified for every d = 4 mod 8 below 3000')
    dd = wf.load(); p = dd['p'].astype(np.int64); o = (p - 1) // np.array(wf.feats()[:, 0]).astype(np.int64)
    cand = np.nonzero((o % 8 == 4) & (o < 4000))[0]; old = new = 0; newlist = []
    for j in cand.tolist():
        pp, d = int(p[j]), int(o[j]); P, L, M = LM(d); F = L if L % pp == 0 else M; assert F % pp == 0
        if pp in (1093, 3511): print(f'p = {pp}: order {d}; p^2 divides its Aurifeuillian factor: {F % (pp * pp) == 0}')
        if P < pp * pp: old += 1
        elif F < pp * pp: new += 1; newlist.append((pp, d)); assert pp not in (1093, 3511)
    print(f'primes below 1e9 with order = 4 mod 8 excluded by Phi_d(2) < p^2 : {old}')
    print(f'additional primes excluded only by the Aurifeuillian factor      : {new}')
    print('   examples (p, order):', newlist[:12])
    frac = float(((o % 8) == 4).mean()); print(f'share of primes whose order of 2 is = 4 mod 8: {frac:.4f}')
