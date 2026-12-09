# Paper A — abc triples and Frey–Hellegouarch curves (32 < c ≤ 16 384)

[![DOI](https://zenodo.org/badge/github/1489680113.svg)](https://doi.org/10.5281/zenodo.25005963)

Manuscript, data and code for *Finite-Shell Geometry of abc Triples and Frey–Hellegouarch Elliptic Curves: Edge Decoupling, 2-Adic Jumps, and an Exact Decomposition of the Faltings–Szpiro Gap*.
Author: Julien Tournier (Independent Researcher, France), ORCID [0009-0004-6298-7303](https://orcid.org/0009-0004-6298-7303).

The compiled manuscript is `paper/main.pdf`. Repository: https://github.com/subwheat/abc-frey-faltings (archived on Zenodo, concept DOI [10.5281/zenodo.25005963](https://doi.org/10.5281/zenodo.25005963), which always resolves to the latest version).

## Contents

| Path | Role |
|---|---|
| `data/hits_169_frey.csv` | the 169 abc hits and their normalised Frey curves (frozen, SHA-256 below) |
| `data/decomposition_3terms_169.csv` | three-term decomposition of `2 h_F / ln N − q` for each hit |
| `scripts/reproduce_data.py` | regenerates both CSV files and checks the frozen SHA-256 |
| `data/ranks_169_pari.csv` | Mordell–Weil ranks of the 169 curves (PARI/GP) |
| `scripts/ranks_pari.py` | regenerates the rank file |
| `data/beyond_shell.csv`, `scripts/beyond_shell.py` | the identities on six triples with c > 16 384 |
| `scripts/verify_pari.py` | independent cross-check with PARI/GP (hits, conductor, Δ_min, h_F) |
| `paper/main.tex`, `paper/refs.bib` | manuscript |
| `paper/scripts/` | numbers and tables (`make_numbers.py`), figures (`make_figures.py`) |

Faltings height: LMFDB normalisation, `h_F = −½ ln covol(Λ_min)` (column `hF_silverman`).
Deligne's normalisation is `h_F + ½ ln π`.

Frozen SHA-256 of `data/ranks_169_pari.csv`:
`3bb8ebffccfb5bd162116ba29bafdf5012aa6cf0034bef0f06e4a508d8770d8b`

Frozen SHA-256 of `data/hits_169_frey.csv`:
`7db5b3c821a750d908e8087bc28ddb243da4d45c3b8235aa73dffc4879afec12`

## Reproduction

Python 3.9 or later.

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
make PY=.venv/bin/python data verify ranks beyond numbers figures pdf
```
