#!/usr/bin/env python3
"""
ranks_pari.py -- Mordell--Weil ranks of the 169 Frey--Hellegouarch curves with PARI/GP (cypari2).

For each curve of data/hits_169_frey.csv: global minimal model, 2-descent bounds (ellrank),
global root number (ellrootno) and, where the 2-descent bounds differ, the analytic rank
(ellanalyticrank). Writes data/ranks_169_pari.csv.
Run from the repository root:  python3 -B scripts/ranks_pari.py
"""
import csv
import os

import cypari2


def main():
    pari = cypari2.Pari()
    pari.allocatemem(2 * 10**9)
    rows = list(csv.DictReader(open(os.path.join("data", "hits_169_frey.csv"), encoding="utf-8")))
    out = ["a,b,c,N_cond,rank_lower,rank_upper,root_number,analytic_rank,L_value,rank,certificate"]
    for r in rows:
        A, B = int(r["A_canon"]), int(r["B_canon"])
        E = pari.ellminimalmodel(pari.ellinit([0, B - A, 0, -A * B, 0]))
        rk = pari.ellrank(E)
        lo, hi = int(rk[0]), int(rk[1])
        w = int(pari.ellrootno(E))
        an, lval = "", ""
        if lo == hi:
            rank, cert = lo, "2-descent"
        else:
            ar = pari.ellanalyticrank(E)
            an, lval = int(ar[0]), f"{float(ar[1]):.10f}"
            if an == 0 and lo == 0:
                rank, cert = 0, "analytic rank 0 (Kolyvagin)"
            else:
                rank, cert = "", "undetermined"
        out.append(f"{r['a']},{r['b']},{r['c']},{r['N_cond']},{lo},{hi},{w},{an},{lval},{rank},{cert}")
    with open(os.path.join("data", "ranks_169_pari.csv"), "w", encoding="utf-8", newline="\n") as fp:
        fp.write("\n".join(out) + "\n")
    print(f"[OK] data/ranks_169_pari.csv ({len(rows)} curves)")


if __name__ == "__main__":
    main()
