#!/usr/bin/env python3
"""
make_numbers.py -- generate paper/gen/numbers.tex and paper/gen/tab_*.tex from the frozen CSV files.

Every number quoted in the text of the manuscript is a macro \\V{key} defined here, so that
each value can be traced to the data files. The SHA-256 digests of the input files are written
at the head of numbers.tex. Requires NumPy and SciPy.
Run from the repository root:  python3 -B paper/scripts/make_numbers.py
"""
import csv
import hashlib
import json
import math
import os

import numpy as np
from scipy.special import ellipk, ellipkm1
from scipy.stats import binomtest, chi2, mannwhitneyu, pearsonr

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(ROOT, "data")
GEN = os.path.join(ROOT, "paper", "gen")
HITS = os.path.join(DATA, "hits_169_frey.csv")
DECOMP = os.path.join(DATA, "decomposition_3terms_169.csv")
PARI_JSON = os.path.join(ROOT, "out", "verify_pari.json")
RANKS = os.path.join(DATA, "ranks_169_pari.csv")
BEYOND = os.path.join(DATA, "beyond_shell.csv")

LN2 = math.log(2.0)
QUARTILES = [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0 + 1e-12)]
SHELLS = [512, 2048, 4096]
BS_LABEL = {
    "Reyssat": r"$2+3^{10}\cdot109=23^5$",
    "de Weger": r"$11^2+3^25^67^3=2^{21}\cdot23$",
    "Nitaj": r"$19\cdot1307+7\cdot29^2\cdot31^8=2^83^{22}5^4$",
    "3^32": r"$1+(3^{32}-1)=3^{32}$",
    "2^81": r"$1+2^{81}=2^{81}+1$",
    "3^64": r"$1+(3^{64}-1)=3^{64}$",
}


def sha256(path):
    with open(path, "rb") as fp:
        return hashlib.sha256(fp.read()).hexdigest()


def fmt(x, nd=3):
    s = f"{x:.{nd}f}"
    if s.startswith("-"):
        s = "-" + s[1:]
    return s


def load():
    h = list(csv.DictReader(open(HITS, encoding="utf-8")))
    d = list(csv.DictReader(open(DECOMP, encoding="utf-8")))
    assert [(r["a"], r["b"], r["c"]) for r in h] == [(r["a"], r["b"], r["c"]) for r in d]
    col = lambda rows, k, t=float: np.array([t(r[k]) for r in rows])
    D = {
        "a": col(h, "a", int), "b": col(h, "b", int), "c": col(h, "c", int),
        "rad": col(h, "rad_abc", int), "N": col(h, "N_cond", int),
        "u2": col(h, "u2_pow", int), "f2": col(h, "f2", int),
        "q": col(h, "q"), "u": col(h, "u"), "sigma": col(h, "sigma"), "hF": col(h, "hF_silverman"),
        "x": col(d, "ln_ab_over_lnc"), "gap": col(d, "gap"), "d_c0": col(d, "d_c0"),
        "d_2ad": col(d, "d_2ad"), "d_bord": col(d, "d_bord"), "imtau": col(d, "im_tau"),
        "absD": [int(r["abs_delta_min"]) for r in h],
        "A": [int(r["A_canon"]) for r in h], "B": [int(r["B_canon"]) for r in h],
    }
    D["lnN"] = np.log(D["N"].astype(float))
    D["lnc"] = np.log(D["c"].astype(float))
    return D


def partial_r(x, y, z):
    """Pearson correlation of x and y after removing a linear fit on z from both."""
    Z = np.vstack([np.ones_like(z), z]).T
    rx = x - Z @ np.linalg.lstsq(Z, x, rcond=None)[0]
    ry = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    return pearsonr(rx, ry)[0]


def logit_fit(X, y):
    """Maximum likelihood logistic regression by Newton's method; returns (beta, loglik, se)."""
    b = np.zeros(X.shape[1])
    for _ in range(100):
        p = 1.0 / (1.0 + np.exp(-X @ b))
        H = X.T @ (X * (p * (1 - p))[:, None])
        step = np.linalg.solve(H, X.T @ (y - p))
        b += step
        if np.abs(step).max() < 1e-12:
            break
    p = 1.0 / (1.0 + np.exp(-X @ b))
    ll = float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))
    return b, ll, np.sqrt(np.diag(np.linalg.inv(H)))


def denom_j(A, B):
    """Denominator of j(E_{A,B}) = c4^3/Delta, from exact integers."""
    C = -A - B
    c4 = 16 * (A * A + A * B + B * B)
    disc = 16 * (A * B * C) ** 2
    return disc // math.gcd(c4 ** 3, disc)


def shares(D, m, c0_shift=0.0):
    """Shares (in %) of the mean gap and of its variance (cov(term, gap)/var(gap))."""
    dc0 = D["d_c0"][m] + 2.0 * c0_shift / D["lnN"][m]
    terms = [dc0, D["d_2ad"][m], D["d_bord"][m]]
    gap = terms[0] + terms[1] + terms[2]
    mean = [100.0 * t.mean() / gap.mean() for t in terms]
    var = [100.0 * np.cov(t, gap)[0, 1] / np.var(gap, ddof=1) for t in terms] if m.sum() > 2 else [float("nan")] * 3
    return gap.mean(), mean, var


def main():
    os.makedirs(GEN, exist_ok=True)
    D = load()
    V = {}
    n = len(D["a"])
    K0 = float(ellipk(0.5))
    c0 = 0.5 * math.log(4.0 * K0 * K0)
    kappa_del = 0.5 * math.log(math.pi)

    # --- exact identities, re-checked in floating point from the integers ------------------
    res_hF = res_gap = res_disc = 0
    for i in range(n):
        a, b, c = int(D["a"][i]), int(D["b"][i]), int(D["c"][i])
        u2, f2 = int(D["u2"][i]), int(D["f2"][i])
        num = 16 * (a * b * c) ** 2
        assert num % (2 ** (12 * u2)) == 0 and num // 2 ** (12 * u2) == D["absD"][i]
        assert int(D["N"][i]) == 2 ** f2 * int(D["rad"][i]) // 2
        Ka, Kb = float(ellipk(a / c)), float(ellipk(b / c))
        hF = 0.5 * math.log(c / (4.0 * Ka * Kb)) - u2 * LN2
        res_hF = max(res_hF, abs(hF - D["hF"][i]))
    V["max_res_hF"] = f"{res_hF:.1e}".replace("e-", r"\cdot 10^{-") + "}"
    res_gap = np.max(np.abs(D["gap"] - D["d_c0"] - D["d_2ad"] - D["d_bord"]))
    V["max_res_gap_csv"] = f"{res_gap:.0e}".replace("e-", r"\cdot 10^{-").replace("-1", "-1") + "}"

    # --- counts ---------------------------------------------------------------------------
    V["n_hits"] = str(n)
    semi = D["f2"] <= 1
    V["n_semi"], V["n_add"] = str(int(semi.sum())), str(int((~semi).sum()))
    for f in (0, 1, 3, 5):
        V[f"n_f2_{f}"] = str(int((D["f2"] == f).sum()))
    V["n_u2_1"] = str(int((D["u2"] == 1).sum()))
    v2 = np.array([((int(a * b * c)) & -(int(a * b * c))).bit_length() - 1 for a, b, c in zip(D["a"], D["b"], D["c"])])
    V["v2_min_semi"] = str(int(v2[D["f2"] == 1].min()))
    V["v2_max_semi"] = str(int(v2[D["f2"] == 1].max()))
    qcount = []
    for j, (lo, hi) in enumerate(QUARTILES):
        m = (D["u"] >= lo) & (D["u"] < hi)
        qcount.append(int(m.sum()))
        V[f"nQ{j+1}"] = str(int(m.sum()))
    V["pct_Q4"] = fmt(100.0 * qcount[3] / n, 1)
    V["pct_imtau"] = fmt(100.0 * (D["imtau"] > 1.5).mean(), 1)

    # --- constants ------------------------------------------------------------------------
    V["c0"] = fmt(c0, 4)
    V["c0_del"] = fmt(c0 - kappa_del, 4)
    V["K0"] = fmt(K0, 4)

    # --- Section 3: sigma/q ------------------------------------------------------------------
    sq = D["sigma"] / D["q"]
    V["r_sq_semi"] = fmt(pearsonr(D["x"][semi], sq[semi])[0])
    V["r_sq_all"] = fmt(pearsonr(D["x"], sq)[0])
    V["r_sigma_q"] = fmt(pearsonr(D["q"], D["sigma"])[0])
    V["r_sigma_q_pc"] = fmt(partial_r(D["q"], D["sigma"], D["lnc"]))
    i_q = int(np.argmax(D["q"]))
    i_s = int(np.argmax(D["sigma"]))
    rank_sigma = lambda i: int((D["sigma"] > D["sigma"][i]).sum()) + 1
    rank_q = lambda i: int((D["q"] > D["q"][i]).sum()) + 1
    for tag, i in (("topq", i_q), ("tops", i_s)):
        V[f"{tag}_abc"] = f"{D['a'][i]}+{D['b'][i]}={D['c'][i]}"
        V[f"{tag}_q"] = fmt(D["q"][i], 4)
        V[f"{tag}_sigma"] = fmt(D["sigma"][i], 3)
        V[f"{tag}_u"] = fmt(D["u"][i], 3)
        V[f"{tag}_rank_q"] = str(rank_q(i))
        V[f"{tag}_rank_sigma"] = str(rank_sigma(i))

    # --- Section 4: heights and gap ---------------------------------------------------------
    hn = D["hF"] / D["lnN"]
    V["r_hq"] = fmt(pearsonr(hn, D["q"])[0])
    m4096 = D["c"] > 4096
    V["n_4096"] = str(int(m4096.sum()))
    V["r_hq_4096"] = fmt(pearsonr(hn[m4096], D["q"][m4096])[0])
    V["r_hq_recal"] = fmt(pearsonr((D["hF"] + c0) / D["lnN"], D["q"])[0])
    V["r_hq_pc"] = fmt(partial_r(hn, D["q"], D["lnc"]))
    V["r_hq_recal_pc"] = fmt(partial_r((D["hF"] + c0) / D["lnN"], D["q"], D["lnc"]))
    V["r_hq_del"] = fmt(pearsonr((D["hF"] + kappa_del) / D["lnN"], D["q"])[0])
    gm, sm, sv = shares(D, np.ones(n, bool))
    V["gap_mean"] = fmt(gm, 4)
    for k, nm in enumerate(("c0", "2ad", "bord")):
        V[f"share_{nm}"] = fmt(sm[k], 1)
        V[f"vshare_{nm}"] = fmt(sv[k], 1)
    gmd, smd, _ = shares(D, np.ones(n, bool), c0_shift=kappa_del)
    V["gap_mean_del"] = fmt(gmd, 4)
    for k, nm in enumerate(("c0", "2ad", "bord")):
        V[f"share_{nm}_del"] = fmt(smd[k], 1)
    _, s5, _ = shares(D, D["f2"] == 5)
    V["share_2ad_f5"] = fmt(s5[1], 1)
    _, sq4, _ = shares(D, (D["u"] >= 0.75))
    V["share_bord_Q4"] = fmt(sq4[2], 1)
    V["share_bord_Q13_max"] = fmt(max(shares(D, (D["u"] >= lo) & (D["u"] < hi))[1][2] for lo, hi in QUARTILES[:3]), 1)

    names = [r"Q1 $[0,\tfrac14)$", r"Q2 $[\tfrac14,\tfrac12)$", r"Q3 $[\tfrac12,\tfrac34)$", r"Q4 $[\tfrac34,1)$"]
    # --- v0.2: stable height, null model, tests, large c ----------------------------------------
    shift = np.array([(math.log(denom_j(A, B)) - math.log(dm)) / 12.0 for A, B, dm in zip(D["A"], D["B"], D["absD"])])
    assert np.all(np.abs(shift[semi]) < 1e-12) and np.all(shift[~semi] < 0)
    g_st = D["gap"] + 2.0 * shift / D["lnN"]
    V["st_shift_vals"] = ", ".join(fmt(v, 3) for v in sorted(set(np.round(2 * shift[~semi], 3))))
    V["gap_st_mean"] = fmt(g_st.mean(), 3)
    V["gap_st_max"] = fmt(g_st.max(), 3)
    V["gap_add_mean"] = fmt(D["gap"][~semi].mean(), 3)
    V["gap_add_st_mean"] = fmt(g_st[~semi].mean(), 3)
    V["gap_max"] = fmt(D["gap"].max(), 3)
    V["gap_del_max"] = fmt((D["gap"] + 2 * kappa_del / D["lnN"]).max(), 3)
    V["q_max"] = fmt(D["q"].max(), 4)
    # null reference for the radial quartile: all coprime pairs a<b with 32<c<=16384
    n_pairs = n_q4 = 0
    for cc in range(33, 16385):
        aa = np.arange(1, (cc + 1) // 2)
        ok = np.gcd(aa, cc) == 1
        n_pairs += int(ok.sum())
        n_q4 += int((ok & ((cc - 2 * aa) / cc >= 0.75)).sum())
    p0 = n_q4 / n_pairs
    V["null_q4"] = fmt(100 * p0, 1)
    V["n_pairs"] = f"{n_pairs:,}".replace(",", r"\,")
    bt = binomtest(qcount[3], n, p0, alternative="greater").pvalue
    V["binom_p"] = f"{bt:.0e}".replace("e-", r"\cdot 10^{-") + "}"
    m4 = D["u"] >= 0.75
    V["mw_q_p"] = fmt(mannwhitneyu(D["q"][m4], D["q"][~m4]).pvalue, 3)
    V["mw_s_p"] = f"{mannwhitneyu(D['sigma'][m4], D['sigma'][~m4]).pvalue:.0e}".replace("e-", r"\cdot 10^{-") + "}"
    V["med_q_Q4"] = fmt(np.median(D["q"][m4]), 3)
    V["med_q_rest"] = fmt(np.median(D["q"][~m4]), 3)
    V["n_distinct_c"] = str(len(set(D["c"].tolist())))
    cvals, ccounts = np.unique(D["c"], return_counts=True)
    V["c_max_mult"] = str(int(cvals[np.argmax(ccounts)]))
    V["c_max_mult_n"] = str(int(ccounts.max()))
    V["r_G_invlnN"] = fmt(pearsonr(D["gap"], 1.0 / D["lnN"])[0])
    V["r_2hF_lnc"] = fmt(pearsonr(2 * D["hF"], D["lnc"])[0])
    V["cross_L"] = fmt(16 * K0 ** 4 / math.pi, 2)
    V["cross_exp"] = fmt((16 * K0 ** 4 / math.pi - math.log(16)) / math.log(10), 1)
    V["n_sigma_gt6"] = str(int((D["sigma"] > 6).sum()))

    # --- Section 5: ranks -------------------------------------------------------------------
    if os.path.exists(RANKS):
        rk = list(csv.DictReader(open(RANKS, encoding="utf-8")))
        assert [(x["a"], x["b"], x["c"]) for x in rk] == [(str(a), str(b), str(c)) for a, b, c in zip(D["a"], D["b"], D["c"])]
        r = np.array([int(x["rank"]) for x in rk])
        cert = [x["certificate"] for x in rk]
        V["rk_n0"], V["rk_n1"] = str(int((r == 0).sum())), str(int((r == 1).sum()))
        V["rk_max"] = str(int(r.max()))
        V["rk_descent"] = str(sum(1 for x in cert if x == "2-descent"))
        V["rk_other"] = str(sum(1 for x in cert if x != "2-descent"))
        odd = [x for x in rk if x["certificate"] != "2-descent"]
        V["rk_other_abc"] = ", ".join(f"{x['a']}+{x['b']}={x['c']}" for x in odd)
        V["rk_other_L"] = ", ".join(fmt(float(x["L_value"]), 3) for x in odd)
        V["rk_other_N"] = ", ".join(x["N_cond"] for x in odd)
        V["rk_parity_ok"] = str(sum(1 for x, rr in zip(rk, r) if (-1) ** rr == int(x["root_number"])))
        one = np.ones(n)
        dums = [(D["f2"] == k).astype(float) for k in (1, 3, 5)]
        X0 = np.column_stack([one, D["lnc"]] + dums)
        _, l0, _ = logit_fit(X0, r)
        b1, l1, se1 = logit_fit(np.column_stack([X0, D["u"]]), r)
        LR = 2 * (l1 - l0)
        V["rk_LR"] = fmt(LR, 2)
        V["rk_p"] = fmt(chi2.sf(LR, 1), 2)
        V["rk_beta"] = fmt(b1[-1], 2)
        V["rk_se"] = fmt(se1[-1], 2)
        _, l2, _ = logit_fit(np.column_stack([X0, np.log(D["imtau"])]), r)
        V["rk_p_imtau"] = fmt(chi2.sf(2 * (l2 - l0), 1), 2)
        T = [r"\begin{tabular}{lrrrr}", r"\toprule", r"Subset & $n$ & rank $0$ & rank $1$ & share of rank $1$\\", r"\midrule"]
        for j, (lo, hi) in enumerate(QUARTILES):
            m = (D["u"] >= lo) & (D["u"] < hi)
            T.append(f"{names[j]} & {m.sum()} & {(r[m] == 0).sum()} & {(r[m] == 1).sum()} & {fmt(100 * r[m].mean(), 1)}\\%\\\\")
        T.append(r"\midrule")
        for f in (0, 1, 3, 5):
            m = D["f2"] == f
            T.append(f"$f_2={f}$ & {m.sum()} & {(r[m] == 0).sum()} & {(r[m] == 1).sum()} & {fmt(100 * r[m].mean(), 1)}\\%\\\\")
        T.append(r"\midrule")
        T.append(f"All & {n} & {(r == 0).sum()} & {(r == 1).sum()} & {fmt(100 * r.mean(), 1)}\\%\\\\")
        T += [r"\bottomrule", r"\end{tabular}"]
        open(os.path.join(GEN, "tab_ranks.tex"), "w", encoding="utf-8").write("\n".join(T) + "\n")

    # --- crossover thresholds a/c at which |Delta_edge| = |Delta_c0| ------------------------------
    def threshold(target):
        lo, hi = -80.0, math.log(0.5)  # bisection on ln(a/c)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            t_ = math.exp(mid)
            if float(ellipk(t_)) * float(ellipkm1(t_)) > target:
                lo = mid
            else:
                hi = mid
        return 1.0 / math.exp(lo)
    def sci(x):
        e = int(math.floor(math.log10(x)))
        return f"{x / 10 ** e:.2f}" + r"\cdot 10^{" + str(e) + "}"
    V["cross_lmfdb"] = sci(threshold(4 * K0 ** 4))
    V["cross_del"] = sci(threshold(4 * K0 ** 4 / math.pi))
    if os.path.exists(BEYOND):
        bs = list(csv.DictReader(open(BEYOND, encoding="utf-8")))
        T = [r"\begin{tabular}{lrrrrrrrr}", r"\toprule",
             r"Triple & $\log_{10}c$ & $\log_{10}(c/a)$ & $f_2$ & $q$ & $\sigma/q$ & $G$ & $\Delta_{c_0}$ & $\Delta_{\mathrm{edge}}$\\", r"\midrule"]
        for x in bs:
            a_, c_ = int(x["a"]), int(x["c"])
            T.append(f"{BS_LABEL.get(x['name'], x['name'])} & {fmt(math.log10(c_), 1)} & {fmt(math.log10(c_ / a_), 1)} & {x['f2']} & {fmt(float(x['q']), 3)} & "
                     f"{fmt(float(x['sigma']) / float(x['q']), 2)} & {fmt(float(x['gap']), 3)} & {fmt(float(x['d_c0']), 3)} & {fmt(float(x['d_edge']), 3)}\\\\")
        T += [r"\bottomrule", r"\end{tabular}"]
        open(os.path.join(GEN, "tab_beyond.tex"), "w", encoding="utf-8").write("\n".join(T) + "\n")
        V["bs_err"] = f"{max(float(x['err_hF']) for x in bs):.0e}".replace("e-", r"\cdot 10^{-") + "}"

    # --- PARI cross-check ------------------------------------------------------------------------
    if os.path.exists(PARI_JSON):
        P = json.load(open(PARI_JSON, encoding="utf-8"))
        pv = P["pari_version"].strip("()").replace(", ", ".")
        V["pari_version"] = pv
        V["pari_n_all"] = str(P["n_hits_c_le_16384"])
        V["pari_cond"] = str(P["n_conductor_agree"])
        V["pari_disc"] = str(P["n_disc_agree"])
        V["lemma_n"] = f"{P['lemma_triples_c_le_512']:,}".replace(",", r"\,")
        assert P["lemma_triples_ok"] == P["lemma_triples_c_le_512"]
        V["pari_dh"] = f"{P['max_abs_diff_hF']:.0e}".replace("e-", r"\cdot 10^{-").replace("{-1", "{-1") + "}"
        assert P["window_equals_csv"]
    else:
        for k in ("pari_version", "pari_n_all", "pari_cond", "pari_disc", "pari_dh", "lemma_n"):
            V[k] = r"\textbf{??}"

    # --- numbers.tex ----------------------------------------------------------------------------
    lines = [
        "% Generated by paper/scripts/make_numbers.py -- do not edit.",
        f"% sha256 data/hits_169_frey.csv          {sha256(HITS)}",
        f"% sha256 data/decomposition_3terms_169.csv {sha256(DECOMP)}",
        f"% sha256 data/ranks_169_pari.csv        {sha256(RANKS) if os.path.exists(RANKS) else 'absent'}",
        f"% sha256 data/beyond_shell.csv           {sha256(BEYOND) if os.path.exists(BEYOND) else 'absent'}",
        r"\newcommand{\V}[1]{\ifcsname V@#1\endcsname\csname V@#1\endcsname\else\errmessage{Undefined value #1}\fi}",
        r"\newcommand{\hitssha}{" + sha256(HITS) + "}",
        r"\newcommand{\rankssha}{" + (sha256(RANKS) if os.path.exists(RANKS) else "absent") + "}",
    ]
    for k in sorted(V):
        lines.append(r"\expandafter\def\csname V@" + k + r"\endcsname{\ensuremath{" + V[k] + "}}")
    open(os.path.join(GEN, "numbers.tex"), "w", encoding="utf-8").write("\n".join(lines) + "\n")

    # --- Table 1: radial quartiles ------------------------------------------------------------------
    rho = 2.0 * D["hF"] / D["lnN"]
    q25 = lambda v: f"{fmt(np.median(v))}\\,[{fmt(np.percentile(v, 25))},{fmt(np.percentile(v, 75))}]"
    T = [r"\begin{tabular}{lrrlrlrr}", r"\toprule",
         r"Quartile of $u$ & $n$ & $\overline{q}$ & median $q$ [IQR] & $\overline{\sigma}$ & median $\sigma$ [IQR] & $\overline{\rho}$ & $\overline{\Img\tau}$\\", r"\midrule"]
    names = [r"Q1 $[0,\tfrac14)$", r"Q2 $[\tfrac14,\tfrac12)$", r"Q3 $[\tfrac12,\tfrac34)$", r"Q4 $[\tfrac34,1)$"]
    for j, (lo, hi) in enumerate(QUARTILES):
        m = (D["u"] >= lo) & (D["u"] < hi)
        T.append(f"{names[j]} & {m.sum()} & {fmt(D['q'][m].mean())} & {q25(D['q'][m])} & {fmt(D['sigma'][m].mean(), 2)} & "
                 f"{q25(D['sigma'][m])} & {fmt(rho[m].mean())} & {fmt(D['imtau'][m].mean(), 2)}\\\\")
    T.append(r"\midrule")
    T.append(f"All & {n} & {fmt(D['q'].mean())} & {q25(D['q'])} & {fmt(D['sigma'].mean(), 2)} & {q25(D['sigma'])} & {fmt(rho.mean())} & {fmt(D['imtau'].mean(), 2)}\\\\")
    T += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(GEN, "tab_quartiles.tex"), "w", encoding="utf-8").write("\n".join(T) + "\n")

    # --- Table 2: podiums -----------------------------------------------------------------------
    T = [r"\begin{tabular}{rlrrrrr}", r"\toprule",
         r" & Triple & $u$ & $q$ & rank $q$ & $\sigma$ & rank $\sigma$\\", r"\midrule",
         r"\multicolumn{7}{l}{\emph{Five largest values of $q$}}\\"]
    for i in np.argsort(-D["q"])[:5]:
        T.append(f" & ${D['a'][i]}+{D['b'][i]}={D['c'][i]}$ & {fmt(D['u'][i], 4)} & {fmt(D['q'][i], 4)} & {rank_q(i)} & {fmt(D['sigma'][i], 3)} & {rank_sigma(i)}\\\\")
    T.append(r"\midrule")
    T.append(r"\multicolumn{7}{l}{\emph{Five largest values of $\sigma$}}\\")
    for i in np.argsort(-D["sigma"])[:5]:
        T.append(f" & ${D['a'][i]}+{D['b'][i]}={D['c'][i]}$ & {fmt(D['u'][i], 4)} & {fmt(D['q'][i], 4)} & {rank_q(i)} & {fmt(D['sigma'][i], 3)} & {rank_sigma(i)}\\\\")
    T += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(GEN, "tab_podium.tex"), "w", encoding="utf-8").write("\n".join(T) + "\n")

    # --- Table 3: decomposition by class, quartile and shell --------------------------------------------
    T = [r"\begin{tabular}{lrrrrrrrr}", r"\toprule",
         r" & & & \multicolumn{3}{c}{Share of mean gap (\%)} & \multicolumn{3}{c}{Share of variance (\%)}\\",
         r"\cmidrule(lr){4-6}\cmidrule(lr){7-9}",
         r"Subset & $n$ & mean $G$ & $\Delta_{c_0}$ & $\Delta_{2\text{-ad}}$ & $\Delta_{\mathrm{edge}}$ & $\Delta_{c_0}$ & $\Delta_{2\text{-ad}}$ & $\Delta_{\mathrm{edge}}$\\", r"\midrule"]

    def row(label, m):
        g, s, v = shares(D, m)
        vs = (fmt(v[0], 1), fmt(v[1], 1), fmt(v[2], 1)) if m.sum() > 2 else ("--", "--", "--")
        return f"{label} & {int(m.sum())} & {fmt(g)} & {fmt(s[0], 1)} & {fmt(s[1], 1)} & {fmt(s[2], 1)} & {vs[0]} & {vs[1]} & {vs[2]}\\\\"

    T.append(row("All hits", np.ones(n, bool)))
    T.append(r"\midrule")
    lab = {0: "good", 1: "multiplicative", 3: "additive", 5: "additive"}
    for f in (0, 1, 3, 5):
        T.append(row(f"$f_2={f}$ ({lab[f]})", D["f2"] == f))
    T.append(r"\midrule")
    for j, (lo, hi) in enumerate(QUARTILES):
        T.append(row(names[j], (D["u"] >= lo) & (D["u"] < hi)))
    T.append(r"\midrule")
    for s in SHELLS:
        T.append(row(f"$c>{s}$", D["c"] > s))
    T += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(GEN, "tab_decomp.tex"), "w", encoding="utf-8").write("\n".join(T) + "\n")

    # --- Appendix: list of hits ----------------------------------------------------------------------
    T = [r"\begin{longtable}{rrrrrrrrrr}", r"\toprule",
         r"$a$ & $b$ & $c$ & $\operatorname{rad}(abc)$ & $q$ & $u$ & $f_2$ & $N$ & $\sigma$ & $h_F$\\", r"\midrule", r"\endhead",
         r"\bottomrule", r"\endfoot"]
    order = np.lexsort((D["a"], D["c"]))
    for i in order:
        T.append(f"{D['a'][i]} & {D['b'][i]} & {D['c'][i]} & {D['rad'][i]} & {fmt(D['q'][i], 4)} & {fmt(D['u'][i], 4)} & "
                 f"{D['f2'][i]} & {D['N'][i]} & {fmt(D['sigma'][i], 4)} & {fmt(D['hF'][i], 4)}\\\\")
    T.append(r"\end{longtable}")
    open(os.path.join(GEN, "tab_hits.tex"), "w", encoding="utf-8").write("\n".join(T) + "\n")
    print(f"[OK] {len(V)} values and 4 tables written to {GEN}")


if __name__ == "__main__":
    main()
