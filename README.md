# Annealed Fisher bounds, normalized-minor Ward identity, and obstructions to one-contraction pairing ceilings in the Holstein model

Does slowing the lattice lower the maximum temperature at which singlet pair correlations can persist? It remains open whether the correlations must decay above a temperature proportional to phonon frequency, uniformly in volume and chemical potential at fixed hopping and attraction. On finite graphs, the static-field average bounds the electronic density response and, in the grand-canonical pure Holstein model, the mean absolute first-order dynamic correction. The Ward identity gives a separate derivative bound. Neither establishes a ceiling for the full interacting model or a superconducting transition.

Figure 1 separates the first-order proof from the Ward result and the obstacles to closing a full bound. In the clean square-lattice metal described in the table, $Q_0$ is the normalized pair-minor matrix at zero field, $\partial_{\mathbf 1}$ shifts all sites together, and $\|\cdot\|_{\mathrm{HS}}$ is the Hilbert-Schmidt norm. The weighted squared norm $\tau V^{-1}\|\partial_{\mathbf 1}^2 Q_0\|_{\mathrm{HS}}^2$ grows as $\Theta(\tau^{-2})$, with thermal energy $\tau$ and site count $V$.

![Schematic of the one-contraction proof route and the separate Ward identity](paper/figures/holstein_setup.png)

The default setting is a finite simple graph with $V$ sites, static attraction $U>0$, hopping $t\ge0$, chemical potential $\mu\in\mathbb R$, thermal energy $\tau=k_{\mathrm B}T>0$, phonon frequency $\Omega$, and optional Hubbard coupling $U_0$. The particle number is $N$, the static field is $b_0$, its distribution is $p_0$, and $T_{\mathrm{pair}}$ is the model pair-decay temperature. The first-order coefficient is $C_1^{\mathrm{phys}}=1/24+\zeta(3)/(8\pi^3)\approx0.0465127$, where $\zeta$ is the Riemann zeta function.
The single-spin energy $\varepsilon$ is measured relative to the chemical potential, and $\rho$ denotes the single-spin density of states per site. The finite-frequency field distribution is $p_{\mathrm{dyn}}$.

| Result | Conditions | Status | Location |
| :-- | :-- | :-- | :-- |
| Static-mode Fisher identity | Any real $U_0$; grand-canonical or fixed $N=0,\ldots,2V$; matrix bound under $p_0$. At fixed $N$, local diagonals average at most $U^{-1}$; uniform response vanishes and gives no near-Fermi projector bound | proved | Theorem 3.1; Corollary A.1(ii) |
| Near-Fermi spectral-weight bound | Grand-canonical, $U_0=0$, any $a>0$; fraction of levels with $\lvert\varepsilon\rvert\le a\tau$ averages at most $2\cosh^2(a/2)\tau/U$ under $p_0$ | proved | Corollary A.1(i) |
| Finite-frequency conditional Fisher bound | $\Omega>0$, $U_0\le0$; grand-canonical only; matrix bound under $p_{\mathrm{dyn}}$ | proved | Theorem 3.2 |
| Weighted Fisher inequality | Static: any real $U_0$, grand-canonical or fixed $N=0,\ldots,2V$; dynamic: $\Omega>0$, $U_0\le0$, grand-canonical only. Every static-field direction and $C^1$ complex scalar or matrix observable of polynomial growth with polynomially bounded directional derivative | proved | Theorem A.2 |
| Normalized-minor Ward bound | Grand-canonical, $U_0=0$; every static field and direction, with averages under $p_0$ | proved | Theorem 4.1 |
| Annealed one-contraction bound $C_1^{\mathrm{phys}}(\Omega/\tau)^2$, no logarithms | Grand-canonical, $U_0=0$, $t,\Omega>0$; $p_0$-average of the absolute derivative of the conditional pair structure factor at $s=0$, where $s\in[0,1]$ scales the dynamic coupling | proved | Theorem 5.1 |
| Weighted square of the second uniform-shift derivative, $\tau V^{-1}\lVert\partial_{\mathbf 1}^2 Q_0\rVert_{\mathrm{HS}}^2\sim\rho(0)/(30\tau^2)$ | Grand-canonical, $U_0=0$; clean square torus, side $L\gg t/\tau$, $t>0$, $\mu\in(-4t,4t)$, $b_0=0$, smooth density of states at zero; thermodynamic then low-temperature limit | proved | Proposition B.1 |
| Extensive reweighting covariance | Synthetic equal-weight two-point measure. The absolute product of the pair-weight contrast per site and the slope contrast divided by $V(\Omega/\tau)^2$ stays bounded above and away from zero as $V$ grows; not established for $p_0$ | proved | Proposition B.2 |
| Dressed-versus-static response comparison | Grand-canonical, $U_0=0$, $\Omega>0$; both responses at the same static field | open | Remark B.3 |
| Coupling-independent closure obstruction | A closure with multiplier below one in an expected, unproved finite-temperature pairing regime at intermediate or strong coupling | conditional | Remark B.3 |
| Frequency-linear ceiling for $T_{\mathrm{pair}}$ | Target $k_{\mathrm B}T_{\mathrm{pair}}\le C(t,U)\Omega$ (possibly with logarithmic factors), uniform in volume and $\mu$ at fixed $t,U$ as $\Omega\downarrow0$ | open | Section 7 |

**Erratum to the archived preprint:** The finite-frequency Fisher proof uses a full-Fock determinant square. It does not establish positivity of the fixed-particle-number marginal or the corresponding single-site bound. The zero response to a uniform shift at fixed particle number still holds where the response is defined, and the static Fisher theorem retains all fixed-$N$ sectors. The normalized-minor Ward and one-contraction results explicitly use grand-canonical free-fermion identities; the one-contraction average uses the static Fisher bound, not the Ward inequality. The two-point covariance equality is exact only for the unsmoothed witness, and linear volume scaling requires persistent contrasts. The closure argument concerns an annealed bound and only rules out divergence where its multiplier is below one. [The revision record](CHANGES-READABLE.md) lists the exact statement edits and other scope corrections.

In the archived C1 proof, the displayed fermionic Matsubara sum has the opposite sign. The self-energy contribution uses the negative of the correctly evaluated sum because it is a hole-occupation correction. The stated self-energy formula and upper bound do not change. In S2 the Gaussian split uses the partition function divided by the free-phonon trace; the integration by parts requires separate integrability of the squared score and Hessian terms. The reweighting slope is for the ratio of the normalized conditional partition function to its static value. The shipped dynamical Fisher check is restricted to a two-site, one-electron antisymmetric mode; the periodic domain-wall replay uses two zero-field strips, not one. The three bibliography page ranges retain their endpoints and use “to”.

Figure 2 evaluates Theorem 5.1's annealed upper bound over $0\le\Omega/\tau\le2$, using the exact coefficient above. This is not measured or simulated data. Zero is a continuous-limit endpoint; the theorem assumes $\Omega>0$.
![Formula evaluation of the exact first-order bound, not experimental or simulated data](paper/figures/pair_bounds.png)

Research record: [Annealed Fisher bounds, normalized-minor Ward identity, and obstructions to one-contraction pairing ceilings in the Holstein model](https://supermatics.io/research/holstein-annealed-fisher-bounds).

Davis Rens, SuperMatics Inc. ([ORCID 0000-0001-5839-5197](https://orcid.org/0000-0001-5839-5197)).
Archived version 1.0.0, released 2026-11-20.

Paper DOI: <https://doi.org/10.5281/zenodo.24413070>
Replay supplement DOI: <https://doi.org/10.5281/zenodo.24413072>
Source: <https://github.com/SuperMatics-Inc/holstein-annealed-fisher-bounds>

## What this paper establishes

The paper is an intermediate, finite-volume methodological result. It is not a pairing ceiling: it proves no frequency-linear bound on the singlet pair-decay temperature of the Holstein model and does not close that open step. The frequency-linear upper bound `k_B T_pair <= C(t,U) Omega` of the spinful Holstein model, uniformly in volume and chemical potential as `Omega -> 0`, remains open.

What the paper establishes on finite graphs:

1. Static and finite-frequency Fisher-information bounds. For the static-mode marginal, integration by parts gives $\mathbb{E}_0[\chi_b]\preceq U^{-1}I_V$ under $p_0$ for any $U_0\in\mathbb{R}$ in the grand-canonical ensemble or any fixed-$N$ sector with $N=0,\ldots,2V$. At fixed $N$, the uniform-shift response vanishes at each field and gives no near-Fermi projector bound, but the local average satisfies $\mathbb{E}_0[(\chi_b)_{zz}]\le U^{-1}$. For $U_0=0$ in the grand-canonical ensemble, the fraction of levels within $a\tau$ of the chemical potential averages at most $2\cosh^2(a/2)\tau/U$ under $p_0$ for every $a>0$. For the exact interacting finite-`Omega` conditional marginal, $\mathbb{E}_{\mathrm{dyn}}[\chi_{b_0}^{\mathrm{cond}}]\preceq U^{-1}I_V$ under $p_{\mathrm{dyn}}$ for $U_0\le0$ in the grand-canonical ensemble only. The finite-frequency fixed-$N$ extension remains open because the positivity argument does not establish canonical positivity.
   The bounds on the respective marginals require no small-hopping cutoff, graph ball-growth hypothesis, or pointwise convexity assumption.
2. A normalized-minor Ward identity in the grand-canonical pure Holstein model ($U_0=0$). The spectral divided differences of the normalized pair-minor matrix $Q_b=(I+\exp(-\beta h_b))^{-1}$ and of the static density response give $\tau\|d_vQ_b\|_{\mathrm{HS}}^2\le(1/8)v^T\chi_bv$ for every static field and direction. The weighted Fisher inequality then gives a bound with the pair weight retained. Normalization removes the partition-function derivative term, which can carry a $\tau^{-1}$ loss in its weighted square.
3. An exact annealed one-contraction bound in the grand-canonical pure Holstein model ($U_0=0$), for $t,\Omega>0$. The mean absolute derivative at $s=0$ is at most $C_1^{\mathrm{phys}}(\Omega/\tau)^2$, without logarithmic factors. The replay encloses the exact coefficient in $[0.0465126,0.0465128]$ (`C1_phys = 1/24 + zeta(3)/(8 pi^3) = 0.0465127...`, with an approximate decimal).

Three obstacles limit this route to a global inequality for the interacting structure factor `S_Omega`: a `Theta(tau^-2)` divergence in the weighted squared second-derivative norm in a clean two-dimensional metal, a `Theta(V (Omega/tau)^2)` reweighting covariance in a synthetic two-point ensemble with persistent contrasts, and the open comparison between the dressed and bare static responses. A closure whose multiplier depends only on `Omega/tau` faces a conditional obstruction where it would rule out expected pairing. The domain-wall calculation is a finite-lattice response diagnostic; the discussion of transverse pairing coherence is heuristic. Neither establishes coexistence in the actual Holstein marginal or a counterexample to the ceiling.

## Contents

```
MANIFEST.sha256          SHA-256 of every other file in this tree
CITATION.cff             citation metadata for the preprint and this supplement
BUILD                    pinned build command, source-date epoch, and PDF facts
LICENSE                  Apache License 2.0
paper/main.pdf           manuscript PDF
paper/main.tex           manuscript source and proof appendices
paper/figures/           source and assets for the explanatory figures
paper/refs.bib           bibliography
replay/replay.py         standalone verification program
replay/README.md         what the program verifies and how to run it
replay/MANIFEST.sha256   SHA-256 of replay.py and replay/README.md, pinned since review
CHANGES-READABLE.md      scope and build evidence for this local revision
```

The archived preprint identified by the Paper DOI above has 13 pages and SHA-256 `0845717f4f10349b7d592e1d79f5a78a589ea386a987433863c41cd1630c289c`. The [tracked manuscript PDF](paper/main.pdf) is a local revision, not the DOI deposit. CI checks its bytes and extracted text, and runs the replay and mutant checks.

## Build

`paper/main.pdf` has 18 pages, 262677 bytes, and SHA-256 `af9fc81f03d2fabcf89fb8f08f9b8163ac8a3aa3c9ce5e71be7168a3260a19c2`. Rebuild from a clean Git archive with Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1795996800`; see [BUILD](BUILD) for the command.

All 18 pages were rendered at 2x and visually checked. The figure sources and assets are tracked under `paper/figures/`; local build and layout scratch can go under the ignored `/_readable/` directory.

## Replay

The checkout paths `replay/replay.py`, [`replay/README.md`](replay/README.md) and `replay/MANIFEST.sha256` correspond to the `SUPPLEMENT/` paths named in the archived manuscript. The pinned replay README's “pointwise Ward domination” refers to pointwise response bounds in the one-contraction check, not the Ward inequality. Its phrase “all parameters” does not supersede the stated hypotheses of the theorems.

`replay/replay.py` needs `mpmath`, `numpy` and `scipy`; no data file and no network access are used.

```
python replay/replay.py            # every check must pass, exit code 0
python replay/replay.py --mutants  # ten corrupted variants must each fail, exit code 0
```

The default run prints one `[CERTIFIED]` line and four `[NUMERICAL]` lines and ends with
`ALL VERIFICATION CHECKS PASSED.`; it covers exact rational identities, 40-digit `mpmath.iv` outward
interval enclosures of `C_vert = zeta(3)/(16 pi^3)`, `C_SE = 1/24 + zeta(3)/(16 pi^3)` and
`C1_phys = 1/24 + zeta(3)/(8 pi^3)`, a two-site, one-electron antisymmetric-mode dynamical Fisher
check via a Kubo block-matrix exponential (not a check of the full grand-canonical theorem),
grand-canonical versus fixed-`N` canonical matrix Fisher identities on a
2-site dimer, a 3-site negative-trace witness for `U_0 > 0`, the normalized-minor Ward bound across 50
random `L = 6` rings and the additional unnormalized-minor term, the spectral one-contraction formula
against direct Matsubara sums and 16-dimensional Fock-space time-ordered perturbation, its pointwise
response bounds across 100 random `L = 6` rings, and the numerical obstruction witnesses on a
`24 x 24` two-dimensional metal, on `L = 4, 8, 12, 16` rings and on a `20 x 20` charge-density-wave
domain-wall diagnostic with two zero-field strips at `x_1=0,10` and `mu=0`; the ratio compares the
`x_1=0` wall with the `x_1=5` bulk row. The mutant run ends with `ALL 10 MUTANTS REJECTED.`

## Status and disclosures

The finite-lattice, sixteen-dimensional Fock-space and quadrature diagnostics in the supplement are
numerical sanity checks only and do not substitute for the analytical proofs, which hold on finite
graphs under the stated hypotheses. No superconducting transition is claimed and no pairing ceiling is established.

AI agents generated the proofs, code and drafts under D. Rens' direction, and separate AI agents carried
out the independent reviews of the cited records. This preprint has not been peer reviewed.
