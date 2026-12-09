#!/usr/bin/env python3
"""
verify_pari.py -- independent cross-check of data/hits_169_frey.csv with PARI/GP (cypari2).

Checks, written independently of scripts/reproduce_data.py:
  1. the list of abc hits with 32 < c <= 16384 (fresh sieve for the radical);
  2. conductor N and minimal discriminant |Delta_min| (PARI ellglobalred);
  3. Lemma 2.1(2) on all coprime triples with c <= 512 (not only hits);
  4. the Faltings height h_F = -1/2 log(covolume of the Neron lattice) (PARI omega
     of the global minimal model), i.e. the LMFDB normalisation.
Writes out/verify_pari.json.  Requires cypari2 (pip install cypari2).
Run from the repository root:  python3 -B scripts/verify_pari.py
"""
import csv
import json
import math
import os
from math import gcd

import cypari2

C_MIN_EXCL, C_MAX = 32, 16384


def main():
    pari = cypari2.Pari()
    pari.set_real_precision(40)
    rows = list(csv.DictReader(open(os.path.join("data", "hits_169_frey.csv"), encoding="utf-8")))

    rad = [1] * (C_MAX + 1)
    for p in range(2, C_MAX + 1):
        if rad[p] == 1:
            for k in range(p, C_MAX + 1, p):
                rad[k] *= p
    all_hits = [
        (a, c - a, c)
        for c in range(3, C_MAX + 1)
        for a in range(1, (c + 1) // 2)
        if gcd(a, c) == 1 and rad[a] * rad[c - a] * rad[c] < c
    ]
    window = [t for t in all_hits if t[2] > C_MIN_EXCL]
    csv_set = {(int(r["a"]), int(r["b"]), int(r["c"])) for r in rows}

    n_cond_ok = n_disc_ok = 0
    max_dh = 0.0
    for r in rows:
        A, B = int(r["A_canon"]), int(r["B_canon"])
        E = pari.ellinit([0, B - A, 0, -A * B, 0])
        gr = pari.ellglobalred(E)
        Em = pari.ellchangecurve(E, gr[1])
        n_cond_ok += int(int(gr[0]) == int(r["N_cond"]))
        n_disc_ok += int(abs(int(Em.disc())) == int(r["abs_delta_min"]))
        w = Em.omega()
        w1, w2 = complex(w[0]), complex(w[1])
        covol = abs((w1.conjugate() * w2).imag)
        max_dh = max(max_dh, abs(-0.5 * math.log(covol) - float(r["hF_silverman"])))

    # Lemma 2.1(2) on every coprime triple a + b = c with c <= 512
    n_trip = n_lemma_ok = 0
    for c in range(3, 513):
        for a in range(1, (c + 1) // 2):
            if gcd(a, c) != 1:
                continue
            b = c - a
            trip = [a, b, -c]
            ev = [t for t in trip if t % 2 == 0][0]
            odds = [t for t in trip if t % 2]
            good = [o for o in odds if o % 4 == 3]
            A, B = (good[0], ev) if good else (-odds[0], -ev)
            E = pari.ellinit([0, B - A, 0, -A * B, 0])
            gr = pari.ellglobalred(E)
            Em = pari.ellchangecurve(E, gr[1])
            N, f2 = int(gr[0]), 0
            while N % 2 == 0:
                N //= 2
                f2 += 1
            D = abs(int(Em.disc()))
            v = ((a * b * c) & -(a * b * c)).bit_length() - 1
            mu, f2_exp = {1: (0, 5), 2: (0, 3), 3: (0, 3), 4: (1, 0)}.get(v, (1, 1))
            n_trip += 1
            n_lemma_ok += int(f2 == f2_exp and D == 16 * (a * b * c) ** 2 // 2 ** (12 * mu))

    res = {
        "pari_version": str(pari.version()),
        "n_hits_c_le_16384": len(all_hits),
        "hits_c_le_32": [list(t) for t in all_hits if t[2] <= C_MIN_EXCL],
        "n_hits_window": len(window),
        "window_equals_csv": set(window) == csv_set,
        "n_rows": len(rows),
        "n_conductor_agree": n_cond_ok,
        "n_disc_agree": n_disc_ok,
        "max_abs_diff_hF": max_dh,
        "lemma_triples_c_le_512": n_trip,
        "lemma_triples_ok": n_lemma_ok,
    }
    os.makedirs("out", exist_ok=True)
    with open(os.path.join("out", "verify_pari.json"), "w", encoding="utf-8") as fp:
        json.dump(res, fp, indent=2)
    print(json.dumps(res, indent=2))
    assert res["window_equals_csv"] and n_cond_ok == n_disc_ok == len(rows) and max_dh < 1e-9 and n_lemma_ok == n_trip


if __name__ == "__main__":
    main()
