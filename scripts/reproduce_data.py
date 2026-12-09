#!/usr/bin/env python3
"""
reproduce_data.py -- Paper A (abc triples and Frey--Hellegouarch curves, 32 < c <= 16384).

Enumerates the abc hits, builds the normalised Frey--Hellegouarch curve of each one,
runs Tate's algorithm at p = 2, computes the conductor, the minimal discriminant and the
Faltings height (LMFDB normalisation, h_F = -1/2 log covolume of the Neron lattice), and
writes:
  data/hits_169_frey.csv
  data/decomposition_3terms_169.csv
The SHA-256 of hits_169_frey.csv is checked against the frozen value.
Run from the repository root:  python3 -B scripts/reproduce_data.py
"""

import os
import math
import hashlib
import numpy as np
from scipy.special import ellipk

X_MAX = 16384
C_MIN_EXCL = 32
EXPECTED_HITS_SHA256 = "7db5b3c821a750d908e8087bc28ddb243da4d45c3b8235aa73dffc4879afec12"


def compute_radicals(limit):
    rad = np.ones(limit + 1, dtype=np.int64)
    is_prime = np.ones(limit + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, limit + 1):
        if is_prime[p]:
            rad[p::p] *= p
            if p * p <= limit:
                is_prime[p * p :: p] = False
    return rad


def vp(n, p):
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def weierstrass_invariants(a1, a2, a3, a4, a6):
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    c4 = b2 * b2 - 24 * b4
    c6 = -b2 * b2 * b2 + 36 * b2 * b4 - 216 * b6
    delta = -b2 * b2 * b8 - 8 * b4 * b4 * b4 - 27 * b6 * b6 + 9 * b2 * b4 * b6
    return b2, b4, b6, b8, c4, c6, delta


def transform_weierstrass(a1, a2, a3, a4, a6, u, r, s, t):
    return (
        (a1 + 2 * s) // u,
        (a2 - s * a1 + 3 * r - s * s) // (u ** 2),
        (a3 + r * a1 + 2 * t) // (u ** 3),
        (a4 - s * a3 + 2 * r * a2 - (t + r * s) * a1 + 3 * r * r - 2 * s * t) // (u ** 4),
        (a6 + r * a4 + r * r * a2 + r * r * r - t * a3 - t * t - r * t * a1) // (u ** 6),
    )


def can_divide_2(a1, a2, a3, a4, a6):
    if a1 % 2 != 0:
        return None
    for s in (0, 1):
        for r in range(4):
            if (a2 - s * a1 + 3 * r - s * s) % 4 != 0:
                continue
            for t in range(8):
                if (a3 + r * a1 + 2 * t) % 8 != 0:
                    continue
                if (a4 - s * a3 + 2 * r * a2 - (t + r * s) * a1 + 3 * r * r - 2 * s * t) % 16 != 0:
                    continue
                if (a6 + r * a4 + r * r * a2 + r * r * r - t * a3 - t * t - r * t * a1) % 64 != 0:
                    continue
                return transform_weierstrass(a1, a2, a3, a4, a6, 2, r, s, t)
    return None


def tate_p2(a1, a2, a3, a4, a6):
    """Algorithme de Tate exact en p = 2 (Silverman, Advanced Topics, IV.9.4)."""
    u_pow = 0
    while True:
        res = can_divide_2(a1, a2, a3, a4, a6)
        if res is None:
            break
        a1, a2, a3, a4, a6 = res
        u_pow += 1

    b2, b4, b6, b8, c4, c6, delta = weierstrass_invariants(a1, a2, a3, a4, a6)
    v_del = vp(delta, 2)
    if v_del == 0:
        return u_pow, 0, delta
    if vp(c4, 2) == 0:
        return u_pow, 1, delta

    r0 = t0 = 0
    for x0 in (0, 1):
        for y0 in (0, 1):
            if (
                (y0 * y0 + a1 * x0 * y0 + a3 * y0 + x0 ** 3 + a2 * x0 * x0 + a4 * x0 + a6) % 2 == 0
                and (a1 * y0 + 3 * x0 * x0 + 2 * a2 * x0 + a4) % 2 == 0
                and (2 * y0 + a1 * x0 + a3) % 2 == 0
            ):
                r0, t0 = x0, y0
                break
    a1, a2, a3, a4, a6 = transform_weierstrass(a1, a2, a3, a4, a6, 1, r0, 0, t0)
    b2, b4, b6, b8, c4, c6, delta = weierstrass_invariants(a1, a2, a3, a4, a6)

    if a6 % 4 != 0:
        return u_pow, v_del, delta
    if b8 % 8 != 0:
        return u_pow, v_del - 1, delta
    if b6 % 8 != 0:
        return u_pow, v_del - 2, delta

    for s in (0, 1):
        for t in (0, 2):
            na = transform_weierstrass(a1, a2, a3, a4, a6, 1, 0, s, t)
            if na[0] % 2 == 0 and na[1] % 2 == 0 and na[2] % 4 == 0 and na[3] % 4 == 0 and na[4] % 8 == 0:
                a1, a2, a3, a4, a6 = na
                break

    c2, c1, c0_ = (a2 // 2) % 2, (a4 // 4) % 2, (a6 // 8) % 2
    if (c2 * c1 + c0_) % 2 == 1:
        return u_pow, v_del - 4, delta
    if (c2 + c1) % 2 == 1:
        if c1 == 1:
            a1, a2, a3, a4, a6 = transform_weierstrass(a1, a2, a3, a4, a6, 1, 2, 0, 0)
        k, n_star = 2, 1
        while True:
            if (a3 // (1 << k)) % 2 == 1:
                return u_pow, v_del - 4 - n_star, delta
            if (a6 // (1 << (2 * k))) % 2 == 1:
                a1, a2, a3, a4, a6 = transform_weierstrass(a1, a2, a3, a4, a6, 1, 0, 0, 1 << k)
            n_star += 1
            if (a4 // (1 << (k + 1))) % 2 == 1:
                return u_pow, v_del - 4 - n_star, delta
            if (a6 // (1 << (2 * k + 1))) % 2 == 1:
                a1, a2, a3, a4, a6 = transform_weierstrass(a1, a2, a3, a4, a6, 1, 1 << k, 0, 0)
            n_star += 1
            k += 1
    else:
        if c1 == 1:
            a1, a2, a3, a4, a6 = transform_weierstrass(a1, a2, a3, a4, a6, 1, 2, 0, 0)
        if (a3 // 4) % 2 == 1:
            return u_pow, v_del - 6, delta
        if (a6 // 16) % 2 == 1:
            a1, a2, a3, a4, a6 = transform_weierstrass(a1, a2, a3, a4, a6, 1, 0, 0, 4)
        if a4 % 16 != 0:
            return u_pow, v_del - 7, delta
        return u_pow, v_del - 8, delta


def main(root_dir="."):
    os.makedirs(os.path.join(root_dir, "data"), exist_ok=True)

    rad = compute_radicals(X_MAX)
    K0 = float(ellipk(0.5))
    c0 = 0.5 * math.log(4.0 * K0 * K0)

    hits_lines = [
        "a,b,c,rad_abc,q,u,A_canon,B_canon,u2_pow,f2,abs_delta_min,N_cond,sigma,hF_silverman"
    ]
    decomp_lines = [
        "a,b,c,u,ln_ab_over_lnc,q,sigma,two_hF_over_lnN,gap,d_c0,d_2ad,d_bord,f2,u2_pow,im_tau"
    ]
    rows = []

    for c in range(C_MIN_EXCL + 1, X_MAX + 1):
        a_arr = np.arange(1, (c + 1) // 2, dtype=np.int64)
        b_arr = c - a_arr
        m = np.gcd(a_arr, b_arr) == 1
        a_arr = a_arr[m]
        b_arr = b_arr[m]
        rabc = rad[a_arr] * rad[b_arr] * rad[c]
        hm = rabc <= c
        if np.any(hm):
            for ah, bh in zip(a_arr[hm], b_arr[hm]):
                a, b = int(ah), int(bh)
                triple = [a, b, -c]
                even_idx = [i for i, x in enumerate(triple) if x % 2 == 0][0]
                B = triple[even_idx]
                odds = [triple[i] for i in range(3) if i != even_idx]
                if odds[0] % 4 == 3:
                    A = odds[0]
                elif odds[1] % 4 == 3:
                    A = odds[1]
                else:
                    A, B = -odds[0], -B

                u_pow, f2, delta_min = tate_p2(0, B - A, 0, -A * B, 0)
                rad_abc = int(rad[a]) * int(rad[b]) * int(rad[c])
                N_cond = (1 << f2) * (rad_abc // 2)
                Ka = float(ellipk(a / c))
                Kb = float(ellipk(b / c))
                im_tau = Kb / Ka
                hF = -0.5 * math.log((1 << (2 * u_pow)) * (4.0 / c) * Ka * Kb)

                # Vérification modulaire exacte de Faltings
                q_mod = math.exp(-2.0 * math.pi * im_tau)
                prod_val = 1.0
                for n in range(1, 50):
                    prod_val *= (1.0 - q_mod ** n) ** 24
                delta_mod = ((2.0 * math.pi) ** 12) * q_mod * prod_val
                hF_check = (1.0 / 12.0) * math.log(abs(delta_min)) - (1.0 / 12.0) * math.log(
                    delta_mod * (im_tau ** 6)
                )
                assert abs(hF - hF_check) < 1e-10

                lnN = math.log(N_cond)
                lnR = math.log(rad_abc)
                q = math.log(c) / lnR
                u = (b - a) / c
                sigma = math.log(abs(delta_min)) / lnN
                fs2 = 2.0 * hF / lnN
                gap = fs2 - q
                d_c0 = -2.0 * c0 / lnN
                d_2ad = -(2.0 * u_pow * math.log(2.0) + q * (f2 - 1) * math.log(2.0)) / lnN
                d_bord = -math.log((Ka * Kb) / (K0 * K0)) / lnN
                assert abs(gap - (d_c0 + d_2ad + d_bord)) < 1e-12

                hits_lines.append(
                    f"{a},{b},{c},{rad_abc},{q:.10f},{u:.10f},{A},{B},{u_pow},{f2},{abs(delta_min)},{N_cond},{sigma:.10f},{hF:.10f}"
                )
                decomp_lines.append(
                    f"{a},{b},{c},{u:.10f},{math.log(a*b)/math.log(c):.10f},{q:.10f},{sigma:.10f},{fs2:.10f},{gap:.10f},{d_c0:.10f},{d_2ad:.10f},{d_bord:.10f},{f2},{u_pow},{im_tau:.10f}"
                )
                rows.append(
                    {
                        "a": a, "b": b, "c": c, "u": u,
                        "ln_ab_over_lnc": math.log(a * b) / math.log(c),
                        "q": q, "sigma": sigma, "hF": hF, "fs2": fs2,
                        "gap": gap, "d_c0": d_c0, "d_2ad": d_2ad, "d_bord": d_bord,
                        "f2": f2, "semi": (f2 <= 1),
                    }
                )

    hits_path = os.path.join(root_dir, "data", "hits_169_frey.csv")
    with open(hits_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(hits_lines) + "\n")

    decomp_path = os.path.join(root_dir, "data", "decomposition_3terms_169.csv")
    with open(decomp_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(decomp_lines) + "\n")

    with open(hits_path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    assert sha == EXPECTED_HITS_SHA256, f"SHA-256 mismatch: {sha}"
    print(f"[OK] hits_169_frey.csv ({len(rows)} rows) SHA-256 verified: {sha}")
    print("[OK] decomposition_3terms_169.csv written")


if __name__ == "__main__":
    main(".")
