# Papier A — v0.2 (2026-12-09) : traitement des relectures

Toutes les vérifications des relecteurs ont été refaites ici avant intégration.

## Grok
1. « asymptotically negligible » : supprimé. L'intro dit que σ/q tend vers 2(1+ln(ab)/ln c) ∈ [4,6] ; seul ρ−q tend vers 0.
2. « entirely explained » : supprimé. La Prop. 4.1 « décrit ». Remarque 4.5 : les parts dépendent de la normalisation, du point de base m0 et de la coquille.
3. Hauteur stable : Remarque 4.6. Décalages −0,693 / −0,924 / −1,155 sur les 43 courbes additives ; gap moyen −0,602 → −0,629 ; G reste négatif (max −0,402). Recalculé : identique au relecteur.
4. Δ_edge ≤ 0 : démontré (Lemme 2.3, log-convexité de K par Hölder). G < 0 devient le Corollaire 4.2 (si q < 2, LMFDB et Deligne).
5. Statistiques : médianes et IQR (Table 1), référence nulle 25,0 % sur 40 799 507 paires premières entre elles (binomial p ≈ 2·10⁻⁴¹, avec réserve d'indépendance), Mann–Whitney q p = 0,005 et σ p = 6·10⁻¹², c répétés signalés, inversion des podiums présentée comme conséquence de (3).
6. Section 5 : un seul test confirmatoire (régression logistique, test du rapport de vraisemblance sur u), ln Im τ en sensibilité seulement, « pre-registered » remplacé par « planned ».
Mineurs : Lemme 2.1 vérifié sur les 39 925 triplets c ≤ 512 ; non-unicité de A pour v2 = 1 (sans effet, vérifié) ; attribution Silverman corrigée ; table 1 en ρ ; colonne variance Δ_2-ad ajoutée ; « at most 2,7 % » ; Corollaire 4.3 en O(q(1+q+ln ln c)/ln c) ; « linear control » défini ; seuil 6 de Szpiro mentionné.

## Gemini
- Section 5 remplie. Rangs recalculés avec PARI 2.19.1 : 120 rang 0, 49 rang 1, identiques aux tables LINEO et TEDEO sur les 169 courbes. Pour 1+6560=6561, rang analytique 0 avec L(E,1) ≈ 2,482 : le rang 0 découle de Gross–Zagier–Kolyvagin, pas seulement de BSD.
- Marqueurs rouges retirés (MSC gardé). Références Serre/Diamond–Kramer et formule des périodes citées, sans numéros de formules non vérifiés.
- Remarque « grands c » : intégrée sous forme exacte (Remarque 4.4). Le terme de bord dépasse le terme de taille quand ln(16c/a) > 16K0⁴/π ≈ 60,18, soit c/a ≳ 10^24,9. Le tableau numérique hypothétique (q = 1,2 fixé) n'a pas été repris.
- « -B » dans l'annexe A : correct dans le PDF (artefact d'extraction).
- Table 3 : colonnes vérifiées, pas de permutation.

## Reste à faire
- Bibliographie : chaque entrée est à vérifier (Crossref / zbMATH).
- Remerciements : texte neutre, à adapter.

# v0.3 (2026-12-09) : ajouts proposés par Julien (vérifiés)
- Lemme 2.1 : preuve complète par l'algorithme de Tate, pour tout triplet premier entre eux (cas v ≥ 4, v = 1, 2, 3). Étapes vérifiées par machine et par PARI sur 39 925 triplets.
- Lemme 2.3 : convexité stricte de ln K, donc Δ_edge strictement monotone en u.
- Remarque 3.2 : σ/q → 4 + 2θ quand a = c^(θ+o(1)).
- Remarque 4.4 : seuil de bascule bord/taille indépendant de N, mais dépendant de la normalisation : c/a ≈ 8,58·10^24 (LMFDB) contre 1,31·10^7 (Deligne).
- Table 5 « beyond the shell » : 6 triplets (Reyssat, de Weger, Nitaj, 3 triplets de bord), calculés avec PARI (scripts/beyond_shell.py). Bascule confirmée pour 1+(3^64−1)=3^64.
- Table des rangs gelée : data/ranks_169_pari.csv, SHA-256 3bb8ebff…70d8b, citée dans la §5.
- Non repris : l'affirmation « ρ−q → 0 si q = o(ln c/ln ln c) » (fausse en général à cause du terme en q²/ln c) et la parenthèse Stewart–Yu (inutile ici).

## v0.4 (2026-12-09) — bibliographie vérifiée
- refs.bib relu entrée par entrée (pages éditeur, Numdam, EuDML, Springer) ; DOI ajoutés.
- Löbrich : JTNB 29(1) 2017, 289–305 (et non 2015).
- Frey 1986 : pages iv+40 ; Szpiro 1990 : titre du volume Astérisque 183.
- Formule d'Ogg : citée via Ogg 1967 et Saito 1988 (numéro de section ATAEC non vérifiable retiré) ; Tate 1975 cité pour l'algorithme.
- Lemme 2.1, cas v ≥ 5 : renvoi à Serre 1987, §4.1.
- Entrées non citées retirées ; en-tête « écrit de mémoire » supprimé.

## v1.0.0 (2026-12-09) — version figée
- Introduction : paragraphe « Related numerical work and motivation » (Nitaj 1993 et 1996, Reken mee met ABC / de Smit, Robert–Stewart–Tenenbaum 2014, de Weger 1998), références vérifiées.
- Remerciements : logiciels utilisés (PARI/GP, mwrank, NumPy, SciPy, mpmath, Matplotlib, LMFDB).
- Dépôt GitHub et archive Zenodo cités dans les Contributions et l'Annexe A ; CITATION.cff et .zenodo.json.

## v1.0.1 (2026-12-09)
- DOI Zenodo (concept) 10.5281/zenodo.25005963 cité dans les Contributions et l'Annexe A ; v1.0.0 = 10.5281/zenodo.25005964.
