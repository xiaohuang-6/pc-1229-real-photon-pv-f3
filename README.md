# PC-1229 — Real-Photon Parity-Violating Structure Function $F_3$ and Test of Its Superconvergence Sum Rule

Reproducible theoretical, analytic, errata-audit, and experimental-feasibility package accompanying a **partial result** for [PC-1229](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1229) (*Measurement of the real-photon parity-violating structure function $F_3$ and test of its superconvergence sum rule*).

## Scope Note

No experimental measurement of the purely electromagnetic real-photon parity-violating structure function $F_3(\omega)$ exists yet; the CERN Gamma Factory–LHC program proposed in `arXiv:2106.06584` has not been built. Accordingly, this submission is a **partial result**: it combines independent reproductions/checks of published results (including Kurek & Łukaszuk Secs. III & V and the Brodsky–Rizzo–Schmidt anomalous-$W$-moment dependence in `hep-ph/9505441`) with clearly separated new additions (formula corrections, massive-$\nu$ counterexample, $C$-odd odderon tension analysis, errata audit across five directly opened OA arXiv `.tex` sources, and a Gamma Factory feasibility and derived-error sensitivity study).

## Contents

- `proof.md` — Complete mathematical and experimental-feasibility monograph (Theorems 1–4 and Section 5), explicit reproduction-vs-new-material separation, verbatim primary-source audit table, and literature synthesis.
- `verify.py` — Independent verification script using `sympy` exact algebra/integrals (including an exact regression check against `hep-ph/9505441` Eqs. (3)–(4) and (8)), `python-flint 0.9.0` (Arb) 80-dps certified enclosures (using `**`, avoiding `arb.pow`), 80-dps `mpmath` quadrature, vectorized 4D Weyl-spinor tree-level Feynman checks, and deterministic seeded `numpy` derived-error sensitivity Monte Carlo.
- `verify.sh` — Single-command deterministic entry point (`PYTHONDONTWRITEBYTECODE=1`, single-thread BLAS).
- `tamper_test.py` — 21/21 adversarial tamper suite asserting both rejection and exact expected error substrings across certificates, sum-rule claims, conventions, `hep-ph/9505441` normalization, primary-source errata, toy sensitivity checks, derived MC error scales, feasibility numbers, and `manifest.json` SHA-256 verification.
- `data/certificates.json` — Certified numerical constants independently re-derived by `verify.py`.
- `check_output.txt` & `summary.json` — Canonical output and parsed `SUMMARY_JSON` emitted by `verify.sh` (byte-identical across double-run and fresh remote `clean-clone` replay).
- `log.md` — Honest chronological research audit trail documenting source catches, self-corrections, and Revisions 1–2.
- `manifest.json` — `pc-manifest/1` SHA-256 digests and byte counts for all tracked files (excluding itself).
- `trace/events.jsonl` — Redacted `pc-trace/1` timestamped research trajectory.

## Reproductions / Checks vs. New Additions

### Checks of previously published results
- Forward PV Compton tensor kinematics, gauge invariance, crossing symmetry, LET ($O(\omega^3)$), partial-fraction dispersion equivalence, and Chen–Cohen–Kao forward projections (`nucl-th/0207038v1`, `hep-ph/0402297v1` Sec. II, `nucl-th/0009031v1` Eq. (178), `arXiv:2106.06584v1` Eq. (2183)).
- **Vanishing of the three tree-level electroweak superconvergence integrals** ($\gamma\nu\to W^+ e^-$, $\gamma e^-\to Z^0 e^-$, $\gamma e^-\to W^-\nu$) — already stated in Kurek & Łukaszuk (`hep-ph/0402297v1`, Sec. III); re-verified independently from 4D Weyl-spinor amplitudes.
- **Violation of the polarized-target sum rule Eq. (1.5)** by $\gamma\nu\to W^+ e^-$ with massless neutrinos — already stated in Kurek & Łukaszuk (`hep-ph/0402297v1`, Sec. III); checked with explicit asymptotic limit $2\sqrt{2}\alpha G_F = 93.740\,\mathrm{pb}$.
- **Anomalous-$W$-moment dependence in $\gamma e^-_L\to W^-\nu$** ($\kappa_W = 1 + \Delta\kappa$, $\lambda = 0$) — **already given in S. J. Brodsky, T. G. Rizzo, and I. Schmidt (`hep-ph/9505441`, *Phys. Rev. D* **52**, 4929 (1995)), Eqs. (3), (4), and (8)** (PV analogue of Altarelli–Cabibbo–Maiani 1972). Setting $x = s/M_W^2 = 1/\epsilon$ and $\lambda = 0$, our $f_{\Delta\sigma_-} = 8\,\sigma_{\mathrm{pol}}/\tilde{\sigma}$ reproduces Eq. (3) identically and Eq. (8)'s large-cutoff form — including the $(\Delta\kappa)^2$ logarithmic divergence $-\frac{3}{4}(\Delta\kappa)^2\ln(s_{\max}/M_W^2)$, constant $+\frac{13}{8}(\Delta\kappa)^2$, and $O(\epsilon\ln\epsilon)$ terms (while BRS Eq. (8) omits the non-log $O(\epsilon)$ and $O(\epsilon^2\ln\epsilon, \epsilon^2, \epsilon^3)$ terms).
- **Violation of superconvergence ($f/\omega \to 0$) by NLO HB$\chi$PT** $F_4^{\mathrm{NLO}}$ and PC $A_3^{\mathrm{NLO}}$ — already stated in Kurek & Łukaszuk (`hep-ph/0402297v1`, Sec. V); checked with explicit upper-half-plane branch-cut continuation and dispersion relations.
- Numerical checks of accurate published values: `nucl-th/0009031v1` Eq. (462) (`-8.757e-9` vs. `-8.8e-9`), `arXiv:2106.06584v1` line 1801 (`FOM = 7.056e-4 s^-1`) and line 1798 (`0.5135` vs. `0.52`), `arXiv:1812.03352v2` ratio `36`, GDH benchmarks (`p: 204.784`, `n: 232.522`, `d: 0.652 μb`), and Łukaszuk (2002) $I_{\mathrm{NLO}}$ scale.

### New additions and corrections in this submission
- **Formula corrections to `hep-ph/0402297v1`:** Restoring finite mass-independent collinear helicity-flip constants ($+8r(1-r)$ in $\gamma\nu\to W^+ e^-$, $+2r$ in $\gamma e^-\to Z^0 e^-$); repairing Eqs. (9.2), (9.6) (printed integral `-4.0` vs. `0`, `-4 ln(1/b)` divergence if only $L$ is fixed), (9.8) (unbalanced paren, sign flip, wrong $L$, printed residual `+2.0` vs. repaired `7.97e-84`), (9.9), (9.11) (`r_Z -> r_W`, repaired `1.25e-83`), (9.12), Eq. (4.1) ($\hat{k}'\cdot\bar{\varepsilon}'_f\equiv 0$), Eq. (4.5) ($g_\rho$ factor), and Appendix B Eqs. (B.3)–(B.4); plus massive-neutrino counterexample $\Delta\sigma_+ = -0.0040163479 \neq 0$ qualifying Eq. (9.5) to $m_\nu = 0$.
- **Explicit $C$-parity / odderon tension analysis** for `arXiv:2106.06584v1` Sec. 7.1 ($(P,C,CP)=(-1,-1,+1)$, $\rho$-tail factor `0.04572` above `5600 GeV`, $\ln\Lambda$ / $\frac{1}{2}\ln^2\Lambda$ divergences for $\alpha_O(0)\ge 1$, contrasted with isovector virtual $\gamma W$-box $F_3^{(0)}$).
- **Certified PDG-2024 / NPDGamma-2018 HB$\chi$PT evaluations** ($I_{\mathrm{NLO}} = +14.702\,\mathrm{pb}$, $\beta_\chi^-$, $\gamma_\chi^-$, $A_{\pi^+}^{\mathrm{th}}$, explicit branch-cut/PV dispersion verification to `5.93e-82` / `0.0`) and an **illustrative toy two-component $d_\Delta^+$ sensitivity table** (NOT a physical bound) varying both the $\pi^+$ asymmetry shape (including sign-changing shapes motivated by Kurek & Łukaszuk Sec. VII) and $\sigma_\Delta^{\mathrm{peak}} \in \{300, 400, 500\}\,\mu\mathrm{b}$.
- **Verbatim primary-source errata audit** across five OA arXiv `.tex` sources (including `arXiv:2106.06584v1` `108` vs. `102.516 GeV`, $I_p^{\mathrm{GDH}}=233\,\mu\mathrm{b}$, NPDGamma quote mismatch, missing $4\pi$ in Gaussian overlap, and `arXiv:1812.03352v2` `appregge.tex` line 42 typo).
- **Gamma Factory feasibility, pair-dilution, and derived-error sensitivity Monte Carlo** (replacing the earlier circular, typed-in-error MC): fixed-target 100 cm $\mathrm{LH}_2$ achieves $\delta A_\gamma = 9.27\times 10^{-10}$ (tagged) / $6.62\times 10^{-9}$ (untagged, $B/S = 50$) in $10^6\,\mathrm{s}$; collider mode ($\sqrt{s}=102.516\,\mathrm{GeV}$, $\omega_{\mathrm{eq}}=5.6\,\mathrm{TeV}$, $\sigma_{\mathrm{tot}}=145.02\,\mu\mathrm{b}$) gives $\delta A_\gamma = 7.67\times 10^{-6}$ (box) / $2.72\times 10^{-5}$ (Gaussian) per $10^7\,\mathrm{s}$ year — implying **derived** per-bin sum-rule integral uncertainties of **`6,012 pb`** (`[0.60, 10] GeV`) and **`11,965 pb`** (`[10, 5600] GeV`) with Donnachie–Landshoff $\sigma_{\mathrm{tot}}^{\gamma p}(\omega)$ (or `6,259` and `14,079 pb` at constant `145.02 μb`), combined **`13,391 pb`** box / **`47,471 pb`** Gaussian (unbalanced 2000-trial MC check: `mean = -48.28 pb`, `std = 13,149.61 pb`, `3-sigma coverage = 0.997`), ~911× larger than `14.7 pb`.

## Key Results Summary

1. **Theorem 1:** Covariant $T^{\mu\nu}_{\mathrm{PV}}$ kinematics & optical-theorem check, plus new $C=-1$ odderon divergence analysis (`0.04572` $\rho$-tail vs. `9.790` / `132.418` at $\Lambda=10^8\,\mathrm{GeV}$).
2. **Theorem 2:** Independent check of K&Ł Sec. III results and reproduction of Brodsky–Rizzo–Schmidt (`hep-ph/9505441`, Eqs. (3), (4), (8) at $\lambda=0$, factor `8` normalization: $I(\epsilon;\Delta\kappa) = (\Delta\kappa)^2(\frac{3}{4}\ln\epsilon + \frac{13}{8}) + \cdots$), plus new Weyl-spinor formula corrections (Eqs. (9.2), (9.6), (9.8), (9.9), (9.11), (9.12), (B.3)–(B.4), massive-$\nu$ $\Delta\sigma_+=-0.004016$).
3. **Theorem 3:** Independent check of K&Ł Sec. V NLO superconvergence violation, plus 80-dps branch-cut/dispersion verification, PDG-2024/NPDGamma-2018 updates ($I_{\mathrm{NLO}}=+14.702\,\mathrm{pb}$), and **illustrative toy** $d_\Delta^+$ sensitivity table (`d_ctr` spanning **`[-2.835e-8, +5.130e-8]`** across constant/sign-changing $\pi^+$ shapes and $\sigma_\Delta\in\{300,400,500\}\,\mu\mathrm{b}$ — **not** a physical bound).
4. **Theorem 4:** Verbatim errata audit across five primary OA arXiv `.tex` sources.
5. **Section 5:** Gamma Factory fixed-target vs. collider feasibility, Bethe–Heitler pair dilution, and non-circular derived-error sensitivity MC (`sigma_tot = 13,391 pb` box / `47,471 pb` Gaussian per 1 yr/bin; `~8.15e6 yr/bin` box for $3\sigma$ sensitivity to `14.7 pb` at fixed $\sigma_{\mathrm{hc}}=5\times 10^{-9}$, vs. `52,959 yr` for single-energy $A_\gamma=10^{-7}$).

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B tamper_test.py
```

Dependencies: Python 3.13, `sympy`, `mpmath`, `python-flint`, `numpy`.
