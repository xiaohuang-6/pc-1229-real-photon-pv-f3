# PC-1229 — Real-Photon Parity-Violating Structure Function $F_3$ and Test of Its Superconvergence Sum Rule

Reproducible theoretical, analytic, errata-audit, and experimental-feasibility package accompanying a **partial result** for [PC-1229](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1229) (*Measurement of the real-photon parity-violating structure function $F_3$ and test of its superconvergence sum rule*).

## Scope Note

No experimental measurement of the purely electromagnetic real-photon parity-violating structure function $F_3(\omega)$ exists yet; the CERN Gamma Factory–LHC program proposed in `arXiv:2106.06584` has not been built. Accordingly, this submission is a **partial result**: it delivers the exact QFT/dispersion/symmetry foundation, first-principles electroweak proofs (including the anomalous-$W$-moment theorem), exact HB$\chi$PT analytic continuation and NPDGamma-updated low-energy bounds, a verbatim primary-source errata audit across five directly opened OA arXiv `.tex` sources, and a quantitative Slurm-verified Gamma Factory feasibility, pair-dilution, and Monte Carlo error-budget study.

## Contents

- `proof.md` — Complete mathematical and experimental-feasibility monograph (Theorems 1–4 and Section 5), verbatim primary-source audit table, and literature synthesis.
- `verify.py` — Independent verification script using `sympy` exact algebra/integrals, `python-flint 0.9.0` (Arb) 80-dps certified enclosures (using `**`, avoiding `arb.pow`), 80-dps `mpmath` quadrature, vectorized 4D Weyl-spinor tree-level Feynman checks, and deterministic seeded `numpy` Monte Carlo pseudo-experiments.
- `verify.sh` — Single-command deterministic entry point (`PYTHONDONTWRITEBYTECODE=1`, single-thread BLAS).
- `tamper_test.py` — 18/18 adversarial tamper suite asserting both rejection and exact expected error substrings across certificates, sum-rule claims, conventions, primary-source errata, feasibility numbers, and `manifest.json` SHA-256 verification.
- `data/certificates.json` — Certified numerical constants independently re-derived by `verify.py`.
- `check_output.txt` & `summary.json` — Canonical output and parsed `SUMMARY_JSON` emitted by `verify.sh` (byte-identical across double-run and fresh remote `clean-clone` replay).
- `log.md` — Honest chronological research audit trail documenting both source catches and self-corrections.
- `manifest.json` — `pc-manifest/1` SHA-256 digests and byte counts for all tracked files (excluding itself).
- `trace/events.jsonl` — Redacted `pc-trace/1` timestamped research trajectory.

## Key Results Verified

1. **Theorem 1 (Covariant QFT kinematics, optical theorem, partial fractions, and odderon tension):** Gauge invariance and crossing antisymmetry of $T^{\mu\nu}_{\mathrm{PV}}$; exact mapping $\Delta\sigma_\gamma = \frac{4\pi^2\alpha}{M\omega}F_3 = \frac{8\pi^2\alpha}{s-M^2}F_3$ to `arXiv:2106.06584` Eq. (2183); forward projection $f^{(-)p}_{1/2} = 2 F_1$, $f^{(-)\gamma}_{h=+1} = -2 F_4$; exact partial-fraction equivalence between the once-subtracted dispersion relation and $\int_{\omega_{\mathrm{th}}}^\infty \omega^{-2} F_3(\omega)\,d\omega = 0$; Regge-tail convergence ($\alpha_\rho(0)=0.55$) vs. simple-pole ($\ln\Lambda$) and maximal ($\ln^2\Lambda$) odderon divergence; exact $C=-1, P=-1, CP=+1$ quantum numbers showing that a non-vanishing $O(\alpha G_F)$ odderon coupling formally breaks the superconvergence sum rule.
2. **Theorem 2 (First-principles EW superconvergence & anomalous-$W$ theorem):** Exact 4D Weyl-spinor checks (Ward identity $\lesssim 10^{-13}$) for $\gamma\nu\to W^+ e^-$, $\gamma e^-\to Z^0 e^-$, and $\gamma e^-\to W^-\nu$; exact $m\to 0^+$ superconvergence proofs (0 in SymPy and $\sim 10^{-83}$ in 80-dps `mpmath` for repaired finite-mass forms); exact anomalous-$W$-moment result for $\gamma e^-_L\to W^-\nu$ showing both SM ($\Delta\kappa=0$) and $O(\Delta\kappa^1)$ vanish while $O((\Delta\kappa)^2)$ diverges as $-\frac{3}{4}(\Delta\kappa)^2\ln(s_{\max}/M_W^2) + \frac{13}{8}(\Delta\kappa)^2$; asymptotic $\sigma(\gamma\nu_L\to W^+ e^-)\to 2\sqrt{2}\alpha G_F = 93.74\,\mathrm{pb}$ violating the polarized-target sum rule; and proof that massive neutrinos ($m_\nu>0$) give $\Delta\sigma_+\neq 0$.
3. **Theorem 3 (HB$\chi$PT $F_4^{\mathrm{NLO}}$, NPDGamma updates, and saturation band):** Exact Taylor series and upper-half-plane branch cut $\arcsin(x+i0^+) = \frac{\pi}{2} + i\operatorname{arccosh}(x)$ verified to `1.57e-40` (dispersion errors `5.93e-82` below and `0.0` above threshold); exact NLO residual $I_{\mathrm{NLO}} = +14.702\,\mathrm{pb}$ (NPDGamma 2018 $h_\pi^1=2.6\times 10^{-7}$) vs. $+26.011\,\mathrm{pb}$ (DDH best $4.6\times 10^{-7}$) and PC $A_3^{\mathrm{NLO}}$ residual $+270.681\,\mu\mathrm{b}$ vs. exact GDH benchmarks ($p: 204.784$, $n: 232.522$, $d: 0.652\,\mu\mathrm{b}$); benchmark two-component $\pi^++\Delta(1232)$ saturation band $d_\Delta^+ \in [2.915, 3.252]\times 10^{-8}$ for $F(0.6\,\mathrm{GeV})\le 0.1$.
4. **Theorem 4 (Verbatim audit of five primary OA arXiv `.tex` sources):** Confirmed errors in `hep-ph/0402297` (Eqs. (4.1), (4.5), (9.2), (9.5), (9.6) integrating to `-4.0` instead of `0`, (9.8) kinematic residual `+2.0` instead of `0` with sign flip and wrong `L`, (9.9), (9.11) `r_Z` for `r_W`, (9.12), (B.3), (B.4)) and `arXiv:2106.06584` ($\sqrt{s}=102.516\,\mathrm{GeV}$ vs. printed `108 GeV`, line 1539 `I_p^{GDH}=233` $\mu$b, internal NPDGamma quote inconsistency, and unstated caveat between odderon $\ln$-growth and superconvergence), while confirming `nucl-th/0009031` Eq. (462) (`-8.76e-9` vs. `-8.8e-9`), `arXiv:2106.06584` line 1801 (`FOM = 7.056e-4 s^-1`), and `arXiv:1812.03352` ratio `36` exact.
5. **Section 5 (Gamma Factory feasibility, pair dilution, and MC error budget):** Fixed-target 100 cm $\mathrm{LH}_2$ achieves $R_{\mathrm{had}} = 1.164\times 10^{12}\,\mathrm{Hz}$ and $\delta A_\gamma = 9.27\times 10^{-10}$ (tagged) or $6.62\times 10^{-9}$ (untagged, $B/S = 50$ Bethe–Heitler pair dilution) in $10^6\,\mathrm{s}$; collider mode ($\sqrt{s}=102.516\,\mathrm{GeV}$, $\omega_{\mathrm{eq}}=5.6\,\mathrm{TeV}$, $\sigma_{\mathrm{tot}}=145.02\,\mu\mathrm{b}$) reaches $\mathcal{L}_{\gamma p} = 1.17\times 10^{31}\,\mathrm{cm}^{-2}\mathrm{s}^{-1}$ (box) / $9.33\times 10^{29}$ (Gaussian), giving $\delta A_\gamma = 7.67\times 10^{-6}$ / $2.72\times 10^{-5}$ per $10^7\,\mathrm{s}$ year — requiring $6.21\,\mathrm{ab}^{-1}$ for $3\sigma$ sensitivity to $A_\gamma = 10^{-7}$ (vs. $0.062\,\mathrm{ab}^{-1}$ for $A_\gamma = 10^{-6}$). Seeded 2000-trial MC confirms null sum-rule closure (`mean = +0.0046 pb`, `std = 2.816 pb`, `3-sigma coverage = 0.999`).

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B tamper_test.py
```

Dependencies: Python 3.13, `sympy`, `mpmath`, `python-flint`, `numpy`.
