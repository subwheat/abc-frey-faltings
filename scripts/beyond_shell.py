#!/usr/bin/env python3
"""
beyond_shell.py -- evaluate the exact identities of Paper A on a few triples with c > 16384.

For each triple: normalised Frey curve, conductor and minimal model (PARI/GP ellglobalred),
check of Lemma 2.1, Faltings height from the PARI periods against the closed form (Prop. 2.2)
to 1e-20, and the three-term decomposition (Prop. 4.1) in the LMFDB and Deligne
normalisations. Writes data/beyond_shell.csv. Requires cypari2 and mpmath.
Run from the repository root:  python3 -B scripts/beyond_shell.py
"""
import math
import os

import cypari2
import mpmath as mp

mp.mp.dps = 50
EXAMPLES = [
    ("Reyssat", 2, 3**10 * 109, 23**5),
    ("de Weger", 11**2, 3**2 * 5**6 * 7**3, 2**21 * 23),
    ("Nitaj", 19 * 1307, 7 * 29**2 * 31**8, 2**8 * 3**22 * 5**4),
    ("3^32", 1, 3**32 - 1, 3**32),
    ("2^81", 1, 2**81, 2**81 + 1),
    ("3^64", 1, 3**64 - 1, 3**64),
]


def normalise(a, b, c):
    triple = [a, b, -c]
    B = [t for t in triple if t % 2 == 0][0]
    odds = [t for t in triple if t % 2]
    good = [o for o in odds if o % 4 == 3]
    return (good[0], B) if good else (-odds[0], -B)


def main():
    pari = cypari2.Pari()
    pari.set_real_precision(60)
    K0 = mp.ellipk(mp.mpf("0.5"))
    c0 = mp.log(2 * K0)
    kdel = mp.log(mp.pi) / 2
    lines = ["name,a,b,c,v2,mu,f2,q,sigma,rho,gap,d_c0,d_2ad,d_edge,gap_deligne,d_c0_deligne,err_hF"]
    for name, a, b, c in EXAMPLES:
        assert a + b == c and math.gcd(a, b) == 1
        A, B = normalise(a, b, c)
        E = pari.ellinit([0, B - A, 0, -A * B, 0])
        gr = pari.ellglobalred(E)
        N = int(gr[0])
        u_scale = int(gr[1][0])
        mu = {1: 0, 2: 1}[u_scale]
        Em = pari.ellchangecurve(E, gr[1])
        dmin = abs(int(Em.disc()))
        fac = pari.factor(a * b * c)
        rad = 1
        for p in fac[0]:
            rad *= int(p)
        n = a * b * c
        v2 = (n & -n).bit_length() - 1
        f2 = (N & -N).bit_length() - 1
        expected = (1, 1) if v2 >= 5 else (1, 0) if v2 == 4 else (0, 3) if v2 in (2, 3) else (0, 5)
        assert (mu, f2) == expected, name
        assert dmin == 16 * n * n // 2 ** (12 * mu) and N == 2 ** f2 * rad // 2
        w = Em.omega()
        h_gp = pari("(w) -> -log(abs(imag(conj(w[1]) * w[2]))) / 2")(w)
        hF_pari = mp.mpf(str(h_gp).replace(" ", ""))
        t = mp.mpf(a) / c
        KK = mp.ellipk(t) * mp.ellipk(1 - t)
        hF = (mp.log(c) - mp.log(4 * KK)) / 2 - mu * mp.log(2)
        err = abs(hF_pari - hF)
        assert err < mp.mpf("1e-20"), (name, err)
        lnN = mp.log(N)
        q = mp.log(c) / mp.log(rad)
        sigma = mp.log(dmin) / lnN
        rho = 2 * hF / lnN
        d_c0 = -2 * c0 / lnN
        d_2 = -(2 * mu + q * (f2 - 1)) * mp.log(2) / lnN
        d_e = -mp.log(KK / K0**2) / lnN
        gap = rho - q
        assert abs(gap - (d_c0 + d_2 + d_e)) < mp.mpf("1e-40")
        d_c0_del = -2 * (c0 - kdel) / lnN
        gap_del = d_c0_del + d_2 + d_e
        vals = [q, sigma, rho, gap, d_c0, d_2, d_e, gap_del, d_c0_del]
        lines.append(f"{name},{a},{b},{c},{v2},{mu},{f2}," + ",".join(mp.nstr(x, 12) for x in vals) + f",{mp.nstr(err, 3)}")
        print(lines[-1])
    with open(os.path.join("data", "beyond_shell.csv"), "w", encoding="utf-8", newline="\n") as fp:
        fp.write("\n".join(lines) + "\n")
    print("[OK] data/beyond_shell.csv")


if __name__ == "__main__":
    main()
