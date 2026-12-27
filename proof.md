# Real-Photon Parity-Violating Structure Function $F_3(\omega)$ and Test of Its Superconvergence Sum Rule

**Target Problem:** [PC-1229](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1229) (`PC-001229`) — *Measurement of the real-photon parity-violating structure function $F_3$ and test of its superconvergence sum rule*

**Status / Scope:** **Partial result.** No experimental measurement of the purely electromagnetic real-photon parity-violating structure function $F_3(\omega)$ currently exists, and the CERN Gamma Factory–LHC colliding-beam configuration outlined in `arXiv:2106.06584` has not been constructed. This monograph therefore does **not** report experimental data or claim an empirical test of the sum rule. It explicitly separates **independent checks/reproductions** of previously published results from **new additions/corrections** contributed here:

| Category | Reproduction / Check of Published Result | New Addition / Correction in This Work |
| :--- | :--- | :--- |
| **Theorem 1** (Kinematics & Regge/odderon) | Forward PV Compton tensor, gauge invariance, crossing, $O(\omega^3)$ LET, partial-fraction dispersion equivalence (`nucl-th/0207038v1`, `hep-ph/0402297v1` Sec. II), Eq. (2183) dictionary (`arXiv:2106.06584v1`), CCK forward projections (`nucl-th/0009031v1` Eq. (178)). | Catching $\hat{k}'\cdot\bar{\varepsilon}'_f\equiv 0$ in `hep-ph/0402297v1` Eq. (4.1); explicit $(P,C,CP)=(-1,-1,+1)$ odderon-tension quantification (`0.04572` $\rho$-tail vs. `9.790` / `132.418` divergence at $\Lambda=10^8\,\mathrm{GeV}$), contrasted with isovector virtual $\gamma W$-box $F_3^{(0)}$. |
| **Theorem 2** (Electroweak processes) | **Vanishing of the three tree-level EW integrals** ($\gamma\nu\to W^+ e^-$, $\gamma e^-\to Z^0 e^-$, $\gamma e^-\to W^-\nu$) and **polarized-target sum-rule violation** for massless-$\nu$ $\gamma\nu\to W^+ e^-$ — **already stated in Kurek & Łukaszuk (`hep-ph/0402297v1`, Sec. III)**; **anomalous-$W$-moment dependence** in $\gamma e^-_L\to W^-\nu$ ($\kappa_W=1+\Delta\kappa$, $\lambda=0$) — **already given in Brodsky, Rizzo & Schmidt (`hep-ph/9505441`, *Phys. Rev. D* **52**, 4929 (1995)), Eqs. (3), (4), (8)** (factor `8` normalization); re-verified independently via 4D Weyl-spinor amplitudes. | Restoring missing finite collinear helicity-flip terms ($+8r(1-r)$, $+2r$); repairing printed errors in Eqs. (9.2), (9.6) (`-4.0` vs. `0`), (9.8) (`+2.0` vs. `7.97e-84`), (9.9), (9.11) (`r_Z\to r_W`, `1.25e-83`), (9.12), (B.3)–(B.4); massive-$\nu$ counterexample $\Delta\sigma_+=-0.0040163479\neq 0$ qualifying Eq. (9.5) to $m_\nu=0$; explicit $2\sqrt{2}\alpha G_F = 93.740\,\mathrm{pb}$ asymptotic limit. |
| **Theorem 3** (HB$\chi$PT & toy model) | **Non-superconvergence of NLO HB$\chi$PT** $F_4^{\mathrm{NLO}}$ and PC $A_3^{\mathrm{NLO}}$ — **already stated in Kurek & Łukaszuk (`hep-ph/0402297v1`, Sec. V)**; GDH benchmarks (`p,n,d`), Chen–Ji threshold ratio, CCK Eq. (462) (`-8.757e-9`), Łukaszuk (2002) $I_{\mathrm{NLO}}$ scale, K&Ł Sec. IV $F\le 0.1$ criterion. | Certified 80-dps $\arcsin(x+i0^+)$ branch-cut & PV dispersion verification (`5.93e-82` / `0.0`); PDG-2024 / NPDGamma-2018 updates ($I_{\mathrm{NLO}}=+14.702\,\mathrm{pb}$, $\beta_\chi^-$, $\gamma_\chi^-$, $A_{\pi^+}^{\mathrm{th}}$); **illustrative toy** two-component $d_\Delta^+$ sensitivity table (not a physical bound) varying $\pi^+$ shape and $\sigma_\Delta^{\mathrm{peak}}\in\{300,400,500\}\,\mu\mathrm{b}$. |
| **Theorem 4** (Errata audit) | Confirmed accurate values: CCK Eq. (462), GF line 1801 `FOM`, GF line 1798 `0.52`, Seng et al. ratio `36`. | Verbatim errata audit across 5 OA arXiv `.tex` sources (`hep-ph/0402297v1`, `2106.06584v1`, `1812.03352v2` typos/inconsistencies, missing $4\pi$ Gaussian factor). |
| **Section 5** (GF feasibility & MC) | Baseline Gamma Factory parameters (`arXiv:2106.06584v1`) and Donnachie–Landshoff $\sigma_{\mathrm{tot}}^{\gamma p}$ fit. | Fixed-target Bethe–Heitler pair dilution ($B/S=50$), box vs. Gaussian luminosity comparison, and non-circular 2000-trial MC with **derived** GF–LHC bin uncertainties (`6,012` / `11,965 pb` DL-integrated; `6,259` / `14,079 pb` at constant `145.02 μb`). |

All symbolic identities, 80-dps `python-flint` (Arb) / `mpmath` checks, Feynman-amplitude tests, and derived-error Monte Carlo simulations are independently reproduced by `verify.sh` (`verify.py`).

---

## 1. Theorem 1 — Covariant QFT Kinematics, Low-Energy Theorem, Dispersion Equivalence, and the Odderon Obstruction

### 1.1 Exact Forward Compton Tensor and Optical-Theorem Dictionary

For a spin-$1/2$ target of mass $M$ and four-momentum $P^\mu$ absorbing an on-shell real photon of four-momentum $q^\mu$ ($q^2 = 0$, $\nu = P\cdot q / M = \omega$ in the lab frame, $s - M^2 = 2M\omega$), the spin-averaged, parity-violating (PV), $T$-conserving forward Compton tensor takes the unique Lorentz-covariant form

$$
T^{\mu\nu}_{\mathrm{PV},\,\mathrm{unpol}}(q, P) = -\frac{i}{2\,P\cdot q}\,\epsilon^{\mu\nu\rho\sigma} q_\rho P_\sigma \, T_3(\nu),
$$

with $\epsilon^{0123} = +1$ and metric $g_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$. SymPy tensor verification in `verify.py` confirms identically:

1. **Electromagnetic gauge invariance:** $q_\mu T^{\mu\nu}_{\mathrm{PV}} = 0$ and $T^{\mu\nu}_{\mathrm{PV}} q_\nu = 0$.
2. **Antisymmetry:** $T^{\mu\nu}_{\mathrm{PV}} = -T^{\nu\mu}_{\mathrm{PV}}$.
3. **Helicity projection:** Contracting $\varepsilon_\mu^*(\xi) T^{\mu\nu}_{\mathrm{PV}} \varepsilon_\nu(\xi)$ with circular polarization vectors $\varepsilon_\pm^\mu = (0, \mp 1, -i, 0)/\sqrt{2}$ along $+\hat{z}$ yields $+\tfrac{1}{2}T_3(\nu)$ for $\xi = +1$ and $-\tfrac{1}{2}T_3(\nu)$ for $\xi = -1$.
4. **Crossing symmetry:** Under $(q,\mu) \leftrightarrow (-q,\nu)$, the Levi-Civita tensor flips sign once from $\mu\leftrightarrow\nu$ and once from $q\to -q$, while $(P\cdot q)^{-1}$ flips sign; thus $T^{\mu\nu}_{\mathrm{PV}}$ is crossing-odd overall, giving $T_3(-\nu + i0^+) = -T_3^*(\nu + i0^+)$ — so $\operatorname{Re} T_3(\nu)$ is odd and $\operatorname{Im} T_3(\nu)$ (hence $F_3(\nu)$) is **even** in $\nu$.

Matching to the inclusive real-photon cross-section decomposition of Budker et al. (`arXiv:2106.06584v1`, Eq. (2183)):

$$
\sigma(\xi, h) = \frac{8\pi^2\alpha}{s - M^2}\left[F_1 - 2h\xi g_1 + \frac{\xi}{2} F_3 + 2h g_5\right],
$$

where $\xi = \pm 1$ is photon circular polarization and $h = \pm 1/2$ is target helicity, averaging over target spin gives

$$
\Delta\sigma_\gamma(\omega) \equiv \sigma_+^T(\omega) - \sigma_-^T(\omega) = \frac{8\pi^2\alpha}{s - M^2} F_3(s) = \frac{4\pi^2\alpha}{M\omega} F_3(\omega).
$$

Therefore, the parity-violating analogue of the Gerasimov–Drell–Hearn (GDH) superconvergence sum rule (Łukaszuk, `nucl-th/0207038v1`; Kurek & Łukaszuk, `hep-ph/0402297v1`, Eq. (1.4)) translates exactly to:

$$
I_{\mathrm{SR}} \equiv \int_{\omega_{\mathrm{th}}}^{\infty} \frac{\sigma_+^T(\omega) - \sigma_-^T(\omega)}{\omega}\,d\omega = \frac{4\pi^2\alpha}{M}\int_{\omega_{\mathrm{th}}}^{\infty} \frac{F_3(\omega)}{\omega^2}\,d\omega = 8\pi^2\alpha\int_{s_{\mathrm{th}}}^{\infty} \frac{F_3(s)}{(s - M^2)^2}\,ds = 0.
$$

(Note that the lower limit $0$ written in `arXiv:2106.06584v1` line 2195 equals $\omega_{\mathrm{th}}$ identically because $F_3(\omega) = 0$ below the first inelastic threshold $\omega_{\mathrm{th}} = m_\pi + m_\pi^2/(2M_p)$ for a proton target in the absence of narrow bound-state resonances.)

### 1.2 Forward Projection of the Chen–Cohen–Kao Amplitude

In the c.m. frame, the four independent $T$-conserving PV Compton structure functions $F_{1\text{--}4}$ (Chen, Cohen, Kao, `nucl-th/0009031v1`, Eq. (178)) give, for $\hat{k}' = \hat{k} = \hat{z}$:

$$
f_{s=+1/2}^{(-)p} = \frac{1}{2}\left(T_{++}^{\uparrow\uparrow} + T_{--}^{\uparrow\uparrow}\right) = 2F_1, \qquad
f_{h=+1}^{(-)\gamma} = \frac{1}{2}\left(T_{++}^{\uparrow\uparrow} + T_{++}^{\downarrow\downarrow}\right) = -2F_4,
$$

verified symbolically in `verify.py` (with $\vec{\varepsilon}_+ \times \vec{\varepsilon}_+^* = -i\hat{z}$). Because `hep-ph/0402297v1` Eq. (4.1) line 364 mistakenly writes $\hat{k}'\cdot\bar{\varepsilon}'_f$ instead of $\hat{k}\cdot\bar{\varepsilon}'_f$, the second part of the $F_2$ structure vanishes identically by transversality ($\hat{k}'\cdot\bar{\varepsilon}'_f = 0$, verified symbolically for arbitrary scattering angle $\theta$).

### 1.3 Low-Energy Theorem and Partial-Fraction Equivalence

For a $T$-conserving, spin-averaged forward amplitude of a target of arbitrary spin, $\operatorname{Re} f_h^{(-)\gamma}(\omega)$ is odd in $\omega$. An $O(\omega)$ term would require a local gauge-invariant, $P$-odd, $T$-even, spin-independent operator linear in $\omega$ for on-shell photons:

- The nucleon anapole operator $\bar{N}\gamma^\mu\gamma_5 N\,\partial^\nu F_{\mu\nu}$ is spin-dependent and vanishes identically on-shell ($\partial^\nu F_{\mu\nu} = 0$).
- The Chern–Simons-like density $\mathbf{A}\cdot\mathbf{B}$ violates local $U(1)_{\mathrm{em}}$ gauge invariance.
- The electric dipole moment operator violates $T$.
- The unique leading gauge-invariant, $P$-odd, $T$-even, spin-independent operator is $\mathbf{E}\cdot\dot{\mathbf{B}} - \dot{\mathbf{E}}\cdot\mathbf{B}$, which scales as $\omega^3 \vec{S}_\gamma\cdot\hat{k}$ for circularly polarized plane waves.

Hence $f_h^{(-)\gamma}(\omega) = O(\omega^3)$ as $\omega\to 0$ (Almond 1969; Kim & Dass 1976; `nucl-th/0207038v1`). Using the exact partial-fraction identity

$$
\frac{\omega'}{\omega'^2 - \omega^2} - \frac{\omega^2}{\omega'(\omega'^2 - \omega^2)} \equiv \frac{1}{\omega'},
$$

the once-subtracted dispersion relation (`nucl-th/0207038v1` Eq. (1.23))

$$
\operatorname{Re} f_h^{(-)\gamma}(\omega) = \frac{\omega^3}{\pi}\mathcal{P}\int_{\omega_{\mathrm{th}}}^{\infty}\frac{\sigma_h^T(\omega') - \sigma_{-h}^T(\omega')}{\omega'(\omega'^2 - \omega^2)}\,d\omega' = -4\pi\omega^3 a_h^{(-)\gamma}(\omega)
$$

is equivalent to the unsubtracted dispersion relation (`hep-ph/0402297v1` Eq. (1.1)) **if and only if** the superconvergence condition $\lim_{|\omega|\to\infty} f_h^{(-)\gamma}(\omega)/\omega = 0$ holds in the upper half-plane, yielding $I_{\mathrm{SR}} = 0$.

### 1.4 $C$-Parity, Furry's Theorem, and the Odderon Obstruction

Checking discrete quantum numbers of the forward Compton operator:

| Operator | $P$ | $C$ | $CP$ | $t$-channel $C=-1$ odderon? |
| :--- | :---: | :---: | :---: | :--- |
| Pure EM $T\{J_\mu^{\mathrm{em}} J_\nu^{\mathrm{em}}\}$ (spin-avg) | $+1$ | $+1$ | $+1$ | Forbidden (Furry's theorem) |
| Weak-inserted $T\{J_\mu^{\mathrm{em}} J_\nu^{\mathrm{em}} \mathcal{L}_W\}$ (spin-avg, $F_3$) | $-1$ | $-1$ | $+1$ | **Allowed** (vector current $\bar{u}\gamma^\sigma u$ is $C=-1$) |

Because $F_3$ couples to the spin-independent nucleon vector current $\bar{u}(P)\gamma^\sigma u(P)$ ($C=-1, P=+1$) and carries odd crossing signature ($\tau = -1$), a $t$-channel Regge exchange of intercept $\alpha(0)$ gives $\Delta\sigma_\gamma(\omega) \sim c\,(\omega/\omega_0)^{\alpha(0)-1}$ and $F_3(\omega) \sim \tilde{c}\,(\omega/\omega_0)^{\alpha(0)}$:

- **Meson Regge ($\rho/\omega$, $\alpha_\rho(0) = 0.55$):** Integrable tail above $\omega_{\max} = 5600\,\mathrm{GeV}$ (GF–LHC kinematic reach, $\omega_0 = 1\,\mathrm{GeV}$):
  $$\int_{\omega_{\max}}^\infty \frac{d\omega}{\omega}\left(\frac{\omega}{\omega_0}\right)^{\alpha_\rho - 1} = \frac{(\omega_{\max}/\omega_0)^{\alpha_\rho - 1}}{1 - \alpha_\rho} = 0.0457196476,$$
  verified identically by 80-dps `mpmath` quadrature and Arb. Superconvergence converges rapidly.
- **Simple-pole odderon ($\alpha_O(0) = 1$, $\Delta\sigma_\gamma \to c \neq 0$):** Logarithmic divergence $\int_{\omega_{\max}}^\Lambda \frac{d\omega}{\omega} = \ln(\Lambda/\omega_{\max}) = 9.790159$ at $\Lambda = 10^8\,\mathrm{GeV}$.
- **Maximal odderon ($\Delta\sigma_\gamma \sim c\ln(\omega/\omega_0)$):** Double-logarithmic divergence $\tfrac{1}{2}(\ln^2\Lambda - \ln^2\omega_{\max}) = 132.417786$ at $\Lambda = 10^8\,\mathrm{GeV}$.

**Key resolution of `arXiv:2106.06584v1` Sec. 7.1:** The Gamma Factory review simultaneously cites the superconvergence sum rule $\int_0^\infty \omega^{-2} F_3(\omega)\,d\omega = 0$ and asserts that the $C$-odd odderon produces logarithmically growing $F_3$-induced cross sections (line 2195), without noting that **any** non-vanishing $O(\alpha G_F)$ photon-impact-factor coupling to a $C=-1$ odderon with $\alpha_O(0) \ge 1$ formally renders the superconvergence integral non-convergent (requiring a subtraction, consistent with the Froissart-like bound $|f_h^{(-)\gamma}| \le C\omega(\ln\omega)^2$ noted in `nucl-th/0207038v1` for finite-range weak exchanges). By contrast, the $\gamma W$-box structure function $F_3^{(0)}$ of Seng et al. (`1807.10197v2`, `1812.03352v2`) involves **virtual** $\gamma$–$W$ interference mediated by isovector $\rho$-trajectory exchange ($\alpha_\rho(0) \approx 0.55$), which is strictly convergent and distinct from a real-photon $F_3$ odderon.

---

## 2. Theorem 2 — Electroweak Sum-Rule Checks, Brodsky–Rizzo–Schmidt Reproduction, and Formula Corrections

*Attribution note (reproduction vs. new material):* (a) Kurek & Łukaszuk (`hep-ph/0402297v1`, Sec. III, lines 246–260) **already state** that the tree-level polarized-photon superconvergence integral Eq. (2.1) vanishes for all three processes ($\gamma\nu\to W^+ e^-$, $\gamma e^-\to Z^0 e^-$, $\gamma e^-\to W^-\nu$) and that $\gamma\nu\to W^+ e^-$ with massless neutrinos violates the polarized-target sum rule Eq. (1.5). (b) S. J. Brodsky, T. G. Rizzo, and I. Schmidt (`hep-ph/9505441`, *Phys. Rev. D* **52**, 4929 (1995), Eqs. (3), (4), and (8)) **already derive** the anomalous-$W$-moment dependence of $\gamma e^-_L\to W^-\nu$ including the $(\Delta\kappa)^2$ logarithmic divergence and constant $13/8$ (at $\lambda = 0$, $x = s/M_W^2 = 1/\epsilon$, up to overall normalization factor `8`). Both (a) and (b) are **reproduced/checked** below from scratch. Our **new additions** in this section are: (i) the finite mass-independent collinear helicity-flip constants ($+8r(1-r)$ and $+2r$), (ii) pinpointing and repairing the printed formula errors in `hep-ph/0402297v1` Eqs. (9.2), (9.6), (9.8), (9.9), (9.11), (9.12), and Appendix B Eqs. (B.3)–(B.4), (iii) the massive-neutrino counterexample $\Delta\sigma_+ \neq 0$ qualifying Eq. (9.5) to $m_\nu = 0$, and (iv) the explicit asymptotic value $2\sqrt{2}\alpha G_F = 93.739554\,\mathrm{pb}$.

We compute all three lowest-order electroweak polarized scattering processes from first principles using explicit 4D Weyl-basis Dirac matrices, circular photon polarizations, exact massive-lepton helicity projectors, and the unitary-gauge $W/Z$ polarization sum $-g^{\mu\nu} + K^\mu K^\nu/M^2$. Every amplitude satisfies the exact electromagnetic Ward identity ($|\mathcal{M}(\varepsilon \to q)|^2 \le 10^{-13}$).

Write cross sections in the common normalization of `hep-ph/0402297v1` Eq. (9.1):

$$
\sigma_n(r_1, r_2, r_3) = \frac{\pi\alpha^2}{2\sin^2\theta_W M_W^2 (1 - r_1)^n}\left[w_1^n P(r_2, r_3) + w_2^n L(r_2, r_3) + w_3^n L_c(r_2, r_3)\right],
$$

with $P(x, y) = \sqrt{1 + x^2 + y^2 - 2(x + y + xy)}$, $L(x, y) = \ln\frac{1+x+y+P(x,y)}{1+x+y-P(x,y)}$, and the **corrected** $u$-channel collinear logarithm

$$
L_c(x, y) \equiv L(x, -y) = \ln\frac{1 + x - y + P(x, y)}{1 + x - y - P(x, y)}.
$$

### 2.1 Process I: $\gamma(\lambda) + \nu(m_\nu) \to W^+ + e^-(m_e)$

For $m_\nu = 0$ and $b = m_e^2/M_W^2 \to 0^+$ ($r = M_W^2/s$, $r_e = b r$, $y = -u/s \in [0, 1-r]$), exact differential cross sections (in units where $f = r\int |M|^2\,dy$) are:

$$
|M_{+,L}|^2 = \frac{4r^2}{y} + \frac{4(1+r)^2}{(1-y)^2} - \frac{4(1-r^2)}{1-y}, \qquad
|M_{-,L}|^2 = 4(1-r)^2\left[\frac{1}{y} + \frac{1}{(1-y)^2} + \frac{1}{1-y}\right].
$$

Crucially, naive $m_e = 0$ integration omits a **finite, mass-independent collinear helicity-flip contribution** $+8r(1-r)$ from $\int m_e^2/(u-m_e^2)^2\,du$ (producing right-handed final $e_R^-$ via $\gamma \to e_L^+ e_R^-$). Including it gives the exact $b \to 0^+$ limit:

$$
f_{\Delta\sigma_-}(r) = 24r(1-r) - 8r(1-r)\ln\frac{1}{r} - 4r(1-2r)\ln\frac{(1-r)^2}{b r},
$$

verified against the exact massive Feynman calculation at $r = 0.2, b = 10^{-5}$ (`err = 1.026e-4`, pure $O(b)$). Exact SymPy integration proves

$$
\int_0^1 \frac{f_{\Delta\sigma_-}(r)}{r}\,dr = 12 - 6 - 6 \equiv 0
$$

independently of $b$ (the $\ln(1/b)$ coefficient $-4\int_0^1 (1-2r)\,dr = 0$).

- **Refutation of `hep-ph/0402297v1` Eq. (9.5) for $m_\nu > 0$:** At $s = 10M_W^2, m_\nu = 0.1M_W, m_e = 0.2M_W$ (Ward residual `9.61e-14`), exact Feynman evaluation yields $\Delta\sigma_+ = -0.0040163479 \neq 0$, because a massive Dirac neutrino of helicity $+1/2$ retains an $O(m_\nu^2/s)$ overlap with $P_L$. Thus $\Delta\sigma_+ = 0$ holds only for $m_\nu = 0$.
- **Asymptotic limit & polarized-target sum-rule violation:** As $s\to\infty$, the $t$-channel spin-1 $W$-exchange yields the constant cross section $\sigma(\gamma\nu_L \to W^+ e^-) \to \frac{2\pi\alpha^2}{s_W^2 M_W^2} = 2\sqrt{2}\alpha G_F = 93.739554\,\mathrm{pb}$ (while cancelling in $\Delta\sigma_-$). Hence $\int (\sigma_s - \sigma_{-s})\,d\omega' = -2\int \sigma\,d\omega'$ diverges linearly as $-\Lambda$.

### 2.2 Process II: $\gamma(\lambda) + e^-(m_e) \to Z^0 + e^-(m_e)$

For $m_e \to 0^+$ ($g_L = -(1 - 2s_W^2)$, $g_R = 2s_W^2$), exact differential cross sections are:

$$
\frac{|M_{+,L}|^2}{g_L^2} = \frac{4(r+y)^2}{y}, \qquad \frac{|M_{-,L}|^2}{g_L^2} = \frac{4(1-r)^2}{y}.
$$

Including the exact finite collinear helicity-flip contribution $+2r$ gives:

$$
\frac{f_{\Delta\sigma_-}(r)}{g_L^2} = r\left[(1-r)(5+3r) - 2(1-2r)\ln\frac{(1-r)^2}{b r}\right],
$$

whose superconvergence integral vanishes identically in SymPy ($3 - 3 = 0$). For **finite** $m_e > 0$, correcting `hep-ph/0402297v1` Eq. (9.8) by (i) balancing the parenthesis in $w_1^2(+)$, (ii) flipping the sign of $w_2^2(\pm)$, and (iii) replacing $L(r_e, r_Z) \to L_c(r_e, r_Z)$ yields exact agreement with our 4D Weyl-spinor Feynman code at $r = 0.5, b = 0.04$ (`max err = 6.939e-15`) and 80-dps integrals:

$$
\left|\int_{s_{\mathrm{th}}}^\infty \frac{\Delta\sigma_\pm(s)}{s - m_e^2}\,ds\right| \le 7.965\times 10^{-84}.
$$

### 2.3 Process III: $\gamma(\lambda) + e^-(m_e) \to W^- + \nu$ and Reproduction of Brodsky–Rizzo–Schmidt (1995)

Introducing an anomalous $W$ magnetic dipole moment $\kappa_W = 1 + \Delta\kappa$ ($g_W = 2 + 2\Delta\kappa$, quadrupole parameter $\lambda = 0$) via the gauge-invariant $\gamma W^+ W^-$ term $\Delta\kappa\,(g^{\gamma\alpha}(-q)^\beta + g^{\alpha\beta} q^\gamma)$, exact tree-level evaluation for $m_e = 0$ yields (verified against 4D Weyl-spinor Feynman amplitudes at $r = 0.25$ for $\Delta\kappa \in \{0, +1, -1, +0.5\}$, `max err = 1.782e-14`):

$$
f_{\Delta\sigma_-}(r; \Delta\kappa) = -\frac{3}{4}(\Delta\kappa)^2(1-r) + \left(26 + 12\Delta\kappa - \frac{1}{4}(\Delta\kappa)^2\right)r(1-r) + 6r^2(1-r) + \left(-8 - 4\Delta\kappa + (\Delta\kappa)^2\right)r\ln\frac{1}{r} + \left(-24 - 8\Delta\kappa\right)r^2\ln\frac{1}{r}.
$$

Integrating over $r \in [\epsilon, 1]$ with UV cutoff $\epsilon = M_W^2/s_{\max} = 1/x_m$ gives (PV analogue of Altarelli–Cabibbo–Maiani 1972):

$$
\int_{M_W^2}^{s_{\max}} \frac{f_{\Delta\sigma_-}(s; \Delta\kappa)}{s}\,ds = (\Delta\kappa)^2\left(\frac{3}{4}\ln\epsilon + \frac{13}{8} - \frac{3}{2}\epsilon + \epsilon\ln\epsilon - \frac{\epsilon^2}{8}\right) + O(\Delta\kappa\,\epsilon\ln\epsilon) + O(\epsilon\ln\epsilon).
$$

Both the Standard Model term ($\Delta\kappa = 0$) and the linear $O(\Delta\kappa^1)$ term vanish identically as $\epsilon \to 0$, while any $\Delta\kappa \neq 0$ induces a logarithmic UV divergence $-\tfrac{3}{4}(\Delta\kappa)^2\ln(s_{\max}/M_W^2) + \tfrac{13}{8}(\Delta\kappa)^2$. **Exact reproduction of Brodsky, Rizzo & Schmidt (`hep-ph/9505441`, *Phys. Rev. D* **52**, 4929 (1995)):** In their Eq. (2), $\sigma = (1-P)(\sigma_{\mathrm{un}} + \xi\sigma_{\mathrm{pol}})$ with $\tilde{\sigma} = \sqrt{2} G_F \alpha = \pi\alpha^2/(M_W^2 s_W^2) \simeq 49.8\,\mathrm{pb}$, so for $P=-1$ we have $\Delta\sigma_- = 4\sigma_{\mathrm{pol}} = \tfrac{1}{2}\tilde{\sigma}\,f_{\Delta\sigma_-}$, i.e., $f_{\Delta\sigma_-} = 8\,\sigma_{\mathrm{pol}}/\tilde{\sigma}$. With $x = s/M_W^2 = 1/r$ and $\lambda = 0$, SymPy in `verify.py` (`thm2_brs95_eq3_eq8_match_ok: True`, `thm2_brs95_norm_factor: 8`) confirms that $8\,\sigma_{\mathrm{pol}}/\tilde{\sigma}$ from BRS Eqs. (3)–(4) reproduces $f_{\Delta\sigma_-}(r;\Delta\kappa)$ **identically**, and multiplying BRS Eq. (8) at $\lambda = 0$ ($x_m = 1/\epsilon$),

$$
\int_1^{x_m} \frac{\sigma_{\mathrm{pol}}(x)}{x}\,dx = \frac{\tilde{\sigma}}{64}\left[(\Delta\kappa)^2\left(13 - 6\ln x_m - 8\frac{\ln x_m}{x_m}\right) + 64\frac{\ln x_m}{x_m}\left(1 + \frac{1}{2}\Delta\kappa\right)\right],
$$

by `8` matches every $O(\ln\epsilon)$, $O(1)$, and $O(\epsilon\ln\epsilon)$ term of our exact integral identically (including the $(\Delta\kappa)^2$ logarithmic divergence and constant `13/8`; BRS Eq. (8) drops only the non-log $O(\epsilon)$ terms $(-\tfrac{3}{2}(\Delta\kappa)^2 - 8\Delta\kappa - 18)\epsilon$ and $O(\epsilon^2\ln\epsilon, \epsilon^2, \epsilon^3)$ terms). At finite $m_e > 0$ ($b = 0.04$), repairing `r_Z -> r_W` in `hep-ph/0402297v1` Eq. (9.11) yields an 80-dps integral of `1.246e-83`.

### 2.4 Appendix B Chiral Couplings Check

In `hep-ph/0402297v1` Eq. (B.4), SymPy confirms identically that $C_{1u}^2 = (g_R^u)^2/(s_W^2 c_W^2)$, $C_{1d}^2 = (g_R^d)^2/(s_W^2 c_W^2)$, $C_{2u}^2 = (g_L^u)^2/(s_W^2 c_W^2)$, and $C_{2d}^2 = (g_L^d)^2/(s_W^2 c_W^2)$ (modulo a harmless sign omission in $C_{1d}$ that squares away). However, Eq. (B.3) duplicates $(x_1 u)$ instead of $(x_1 s)$ in the $C_{3us}^2$ term, and Eq. (B.4) duplicates label `C_{3ud}` for `C_{3us}`.

---

## 3. Theorem 3 — HB$\chi$PT $F_4^{\mathrm{NLO}}$ Superconvergence Check, Analytic Continuation, NPDGamma Updates, and Toy $d_\Delta^+$ Sensitivity

*Attribution note (reproduction vs. new material):* Kurek & Łukaszuk (`hep-ph/0402297v1`, Sec. V, lines 394–411) **already state** that NLO HB$\chi$PT $F_4^{\mathrm{NLO}}(\omega)$ and parity-conserving $A_3^{\mathrm{NLO}}(\omega)$ violate the superconvergence condition $f/\omega\to 0$ (because $\operatorname{Re}(F_4^{\mathrm{NLO}}/\omega)$ tends to a nonzero constant as $\omega\to\infty$). That violation is listed here as a **check**. Our **new additions** in this section are the explicit 80-dps upper-half-plane branch-cut and Cauchy-PV dispersion verification, the PDG-2024/NPDGamma-2018 Arb-certified updates, and the **illustrative toy** sensitivity table in Section 3.3.

### 3.1 Exact Branch Cut and Dispersion Proof for $h(x) = x - x^{-1}\arcsin^2(x)$

In NLO HB$\chi$PT (`nucl-th/0009031v1` Eq. (302); `hep-ph/0402297v1` Eq. (4.3)),

$$
F_4^{\mathrm{NLO}}(\omega) = -C_{\mathrm{NLO}}\,m_\pi\,h\!\left(\frac{\omega + i0^+}{m_\pi}\right), \qquad C_{\mathrm{NLO}} \equiv \frac{e^2 g_A h_\pi^1 \mu_n}{8\sqrt{2}\pi^2 M_p F_\pi}.
$$

1. **Exact threshold Taylor series:** $h(x) = -\tfrac{1}{3}x^3 - \tfrac{8}{45}x^5 - \tfrac{4}{35}x^7 + O(x^9)$ (SymPy exact).
2. **Exact upper-half-plane analytic continuation ($x > 1$):** Since $\arcsin(x + i0^+) = \tfrac{\pi}{2} + i\operatorname{arccosh}(x)$ (verified to `1.567e-40` against `mpmath.asin`),
   $$\operatorname{Re} h(x) = x - \frac{1}{x}\left[\frac{\pi^2}{4} - \operatorname{arccosh}^2(x)\right], \qquad \operatorname{Im} h(x + i0^+) = -\frac{\pi}{x}\operatorname{arccosh}(x) < 0.$$
3. **Exact non-superconvergence sum rule:** Substituting $x = \cosh t$ proves identically
   $$\frac{2}{\pi}\int_1^\infty \frac{|\operatorname{Im} h(x')|}{x'^2}\,dx' = 2\int_0^\infty \frac{t\sinh t}{\cosh^3 t}\,dt = 1$$
   (80-dps error `0.0`). Consequently, both the unsubtracted-minus-contact dispersion relation $h(x) = x + \frac{2x}{\pi}\int_1^\infty \frac{\operatorname{Im} h(x')}{x'^2 - x^2}\,dx'$ and the subtracted form $h(x) = \frac{2x^3}{\pi}\int_1^\infty \frac{\operatorname{Im} h(x')}{x'^2(x'^2 - x^2)}\,dx'$ hold identically below ($x_0 = 0.5$, err `5.93e-82`) and via Cauchy principal value above ($x_0 = 2.5$, err `0.0`) threshold.

### 3.2 Exact NLO Sum-Rule Residual and Modern NPDGamma-2018 Benchmarks

Using PDG 2024 constants ($\alpha^{-1} = 137.035999177$, $M_p = 0.938272\,\mathrm{GeV}$, $F_\pi = 92.4\,\mathrm{MeV}$, $g_A = 1.2754$, $\mu_p = 2.79285$, $\mu_n = -1.91304$, $m_\pi = 139.570\,\mathrm{MeV}$) and NPDGamma 2018 $h_\pi^1 = (2.6 \pm 1.2_{\mathrm{stat}} \pm 0.2_{\mathrm{syst}})\times 10^{-7}$ (Blyth et al., *Phys. Rev. Lett.* **121**, 242002 (2018)):

| Quantity | Value (Arb / 80-dps) | Context / Comparison |
| :--- | :---: | :--- |
| $I_{\mathrm{NLO}} = 2\pi |C_{\mathrm{NLO}}|$ (NPDGamma $2.6\times 10^{-7}$) | **$+14.701679\,\mathrm{pb}$** | Exact UV residual of NLO HB$\chi$PT |
| $I_{\mathrm{NLO}}$ (DDH best $4.6\times 10^{-7}$) | **$+26.010663\,\mathrm{pb}$** | Matches Łukaszuk (2002) $\sim +30\,\mathrm{pb}$ scale |
| PC $A_3^{\mathrm{NLO}}$ subtraction $\alpha g_A^2/(2F_\pi^2)$ | **$270.680616\,\mu\mathrm{b}$** | $1.322\times I_p^{\mathrm{GDH}}$ (explains $O(p^3)$ GDH failure) |
| $I_p^{\mathrm{GDH}}$ / $I_n^{\mathrm{GDH}}$ / $I_d^{\mathrm{GDH}}$ | $204.784481$ / $232.521600$ / $0.651938\,\mu\mathrm{b}$ | Spin-1 $\kappa_d = (\mu_d M_d/M_p - 2)/2 = -0.1430$ |
| $\beta_\chi^-$ / $\gamma_\chi^-$ (NPDGamma) | $2.010391\times 10^{-8}$ / $-5.720971\times 10^{-9}$ | Updated from Łukaszuk (2002) $4\times 10^{-8}$, $-1\times 10^{-8}$ |
| Chen–Ji threshold $A_{\pi^+}^{\mathrm{th}}/h_\pi^1$ | $0.513516$ | $A_{\pi^+}^{\mathrm{th}} = 1.335143\times 10^{-7}$ at NPDGamma central |
| CCK Eq. (462) $A_{\gamma\gamma}(70\,\mathrm{MeV}, \pi/2)$ | $-8.756656\times 10^{-9}$ | Confirms printed `-8.8e-9` exact (with $h_\pi^1=5\times 10^{-7}$) |

### 3.3 Illustrative Toy Two-Component Sensitivity Model for $d_\Delta^+$ (Not a Physical Bound)

The earlier draft quoted a single narrow band $[2.915, 3.252]\times 10^{-8}$ from a fixed two-component model holding $A_{\pi^+}(\omega) = A_{\pi^+}^{\mathrm{th}}$ constant up to $\omega_{\mathrm{sat}} = 0.60\,\mathrm{GeV}$ with $\sigma_\Delta^{\mathrm{peak}} = 500\,\mu\mathrm{b}$. **We withdraw that band as a physical saturation bound on $d_\Delta^+$.** As Kurek & Łukaszuk (`hep-ph/0402297v1`, Sec. VII, Figs. `asym4`–`asym5`, lines 640–643) explicitly show, in their strong-interaction-corrected ($K=3$) models 4 and 5 the $\pi^+$ asymmetry is **positive at threshold and negative near $0.5\,\mathrm{GeV}$** (not constant), and changing $\sigma_\Delta^{\mathrm{peak}}$ from $500\,\mu\mathrm{b}$ to $300\,\mu\mathrm{b}$ (the value used in Section 5) directly rescales $d_\Delta^+$ by $5/3$.

To illustrate the extreme model sensitivity using Kurek & Łukaszuk's Sec. IV criterion $F(\omega_{\mathrm{sat}}) = |I_0|/I_1 \le 0.1$ at $\omega_{\mathrm{sat}} = 0.60\,\mathrm{GeV}$, `verify.py` keeps the same toy cross-section envelopes ($\sigma_{\pi^+}(\omega) = 150\,\mu\mathrm{b}\sqrt{1 - \omega_{\mathrm{th}}^2/\omega^2}\,(\omega_{\mathrm{th}}/\omega)$, Breit–Wigner $\Delta(1232)$ with $C_3^V = 1.6, \Lambda_\chi = 1\,\mathrm{GeV}$, and NPDGamma-2018 central $h_\pi^1 = 2.6\times 10^{-7}$), and computes exact bisected roots across **four $\pi^+$ asymmetry shapes** — constant positive plus three sign-changing linear profiles $A_{\pi^+}(\omega) = A_{\pi^+}^{\mathrm{th}}[1 - (\omega - \omega_{\mathrm{th}})/(\omega_0 - \omega_{\mathrm{th}})]$ crossing zero at $\omega_0 \in \{0.35, 0.30, 0.25\}\,\mathrm{GeV}$ — and **three $\Delta(1232)$ peak cross sections** $\sigma_\Delta^{\mathrm{peak}} \in \{500, 400, 300\}\,\mu\mathrm{b}$:

| $A_{\pi^+}(\omega)$ toy profile ($A(0.50)/A_{\mathrm{th}}$) | $I_{\pi^+}$ [pb] | $\sigma_\Delta^{\mathrm{peak}}$ [$\mu$b] | Zero-crossing $d_\Delta^+$ | $F(\omega_{\mathrm{sat}})\le 0.1$ interval |
| :--- | :---: | :---: | :---: | :---: |
| Constant positive (`+1.000`) | `+21.5528` | `500` | `+3.078234e-08` | `[+2.915047e-08, +3.252186e-08]` |
| Constant positive (`+1.000`) | `+21.5528` | `400` | `+3.847793e-08` | `[+3.643809e-08, +4.065232e-08]` |
| Constant positive (`+1.000`) | `+21.5528` | `300` | `+5.130390e-08` | `[+4.858412e-08, +5.420309e-08]` |
| Sign-changing $\omega_0=0.35\,\mathrm{GeV}$ (`-0.750`) | `+4.8176` | `500` | `+6.880658e-09` | `[+5.177483e-09, +8.696575e-09]` |
| Sign-changing $\omega_0=0.35\,\mathrm{GeV}$ (`-0.750`) | `+4.8176` | `300` | `+1.146776e-08` | `[+8.629138e-09, +1.449429e-08]` |
| Sign-changing $\omega_0=0.30\,\mathrm{GeV}$ (`-1.333`) | `-0.7590` | `500` | `-1.083974e-09` | `[-3.040069e-09, +9.154207e-10]` |
| Sign-changing $\omega_0=0.30\,\mathrm{GeV}$ (`-1.333`) | `-0.7590` | `300` | `-1.806624e-09` | `[-5.066781e-09, +1.525701e-09]` |
| Sign-changing $\omega_0=0.25\,\mathrm{GeV}$ (`-2.499`) | `-11.9094` | `500` | `-1.700935e-08` | `[-1.985176e-08, -1.440206e-08]` |
| Sign-changing $\omega_0=0.25\,\mathrm{GeV}$ (`-2.499`) | `-11.9094` | `300` | `-2.834891e-08` | `[-3.308626e-08, -2.400344e-08]` |

*(Intermediate `400 ub` entries for the sign-changing profiles scale identically by `5/4` relative to `500 ub`.)* Varying only these two toy assumptions moves the central value across **`[-2.834891e-08, +5.130390e-08]`**, spanning **both signs and zero** — well outside the old constant-$500\,\mu\mathrm{b}$ range. Moreover, NPDGamma-2018's $\pm 1\sigma$ uncertainty ($h_\pi^1 \in [1.383, 3.817]\times 10^{-7}$) scales every row linearly by $[0.5321\times, 1.4679\times]$, and the toy model omits $\pi^0$ channels, non-resonant $\rho/\omega$ exchanges, $\mu^*$ and $h_E$ couplings, and unitarized partial waves. It therefore serves strictly as a qualitative sensitivity illustration, **not** as a bound on $d_\Delta^+$.

---

## 4. Theorem 4 — Verbatim Primary-Source Errata Audit

All entries below were checked directly against extracted OA arXiv `.tex` sources (subsequently deleted from scratch before commit):

| Source (arXiv / journal) | Location | Printed Statement | Verified Exact Result / Status |
| :--- | :--- | :--- | :--- |
| `hep-ph/0402297v1` (PRC 70, 065204) | Eq. (4.1), l. 364 | $\hat{k}'\cdot\bar{\varepsilon}'_f$ | Should be $\hat{k}\cdot\bar{\varepsilon}'_f$ ($\hat{k}'\cdot\bar{\varepsilon}'_f \equiv 0$) |
| `hep-ph/0402297v1` | Eq. (4.5), l. 471 | $g_\rho = 0.43\,4\pi \Rightarrow \mu^* \simeq 0.55 h_\rho^0$ | Printed $g_\rho$ gives `0.223977`; $g_\rho^2/(4\pi) = 0.43$ gives `0.520646` |
| `hep-ph/0402297v1` | Eq. (9.2), l. 722 | $L(-r_2, r_3)$ | Typo for $L(r_2, -r_3)$ (with $P(r_2, r_3)$) |
| `hep-ph/0402297v1` | Eq. (9.5), l. 770 | $\Delta\sigma_+ = 0$ (massive $\nu$) | False for $m_\nu > 0$: exact $\Delta\sigma_+ = -0.0040163479$ at $s=10M_W^2, m_\nu=0.1M_W, m_e=0.2M_W$ |
| `hep-ph/0402297v1` | Eq. (9.6), ll. 777–779 | $w_1^2=-24r_W$, $w_2^2=4r_W(1-2r_W)$, $w_3^2=8r_W(1-r_W)$ | Integrates to **`-4.0`** (not `0`); if only $L$ fixed, diverges as `-4 ln(1/b)`; repaired $m\to 0^+$ integrates to `0` |
| `hep-ph/0402297v1` | Eq. (9.8), ll. 809–819 | Unbalanced paren in $w_1^2(+)$; $+w_2^2 L(r_e,r_Z)$ | Kinematic residual **`+2.0`** (not `0`); fixed $-w_2^2 L_c(r_e,r_Z)$ matches Feynman to `6.939e-15` and integrates to `7.965e-84` |
| `hep-ph/0402297v1` | Eq. (9.9), l. 828 | $(1 - r_Z^2) + r_Z^2$ | Simplifies identically to `1` |
| `hep-ph/0402297v1` | Eq. (9.11), l. 849 | $\sigma_2(r_e, r_Z, 0)$ | Typo for $\sigma_2(r_e, r_W, 0)$ (repaired 80-dps integral: `1.246e-83`) |
| `hep-ph/0402297v1` | Eq. (9.12), l. 864 | Missing `)` in $w_2^3$ | Syntax omission |
| `hep-ph/0402297v1` | Eqs. (B.3)–(B.4) | `(x_1 u)` in $C_{3us}^2$; dup `C_{3ud}`; $+1/3$ in $C_{1d}$ | Should be `(x_1 s)`, label `C_{3us}`, and $-1/3$ (couplings' squares exact) |
| `2106.06584v1` (AdP 2100284) | Eq. (2179) | $\sqrt{4M_p\gamma_p\omega} \le 108\,\mathrm{GeV}$ | Exact: `102.511694 GeV` (non-rel), `102.515987 GeV` (rel), `-5.48 GeV` |
| `2106.06584v1` | l. 1539 | $I_p^{\mathrm{GDH}} = 233\,\mu\mathrm{b}$ | Subscript typo for neutron $I_n^{\mathrm{GDH}}$ (`232.522 ub`) |
| `2106.06584v1` | l. 712 vs. l. 1788 | $(2.6\pm 1.2\pm 0.2)$ vs. $(2.7\pm 1.8)\times 10^{-7}$ | Internal quote inconsistency for NPDGamma `h_pi^1` |
| `2106.06584v1` | l. 2195 | Sum rule + odderon $\ln$-growth | Unstated formal tension: $\alpha_O(0)\ge 1$ breaks sum-rule convergence |
| `2106.06584v1` | ll. 1798, 1801 | `0.52`, $\mathrm{FOM} \sim 7\times 10^{-4}\,\mathrm{s}^{-1}$ | **Confirmed accurate:** `0.513516` and `7.056e-4 s^-1` |
| `2106.06584v1` | l. 2264 | Box area $(16\,\mu\mathrm{m})^2$ | Omits $4\pi \approx 12.57$ Gaussian overlap factor |
| `nucl-th/0009031v1` (PRC 64, 055206) | Eq. (462) | $A_{\gamma\gamma}(70\,\mathrm{MeV},\pi/2) \sim -8.8\times 10^{-9}$ | **Confirmed accurate:** `-8.756656e-9` |
| `1812.03352v2` (PRD 100, 013001) | `appregge.tex` l. 42 | $F_3^{(0)}(x) = \tfrac{1}{24} u_V^p(x)$ | Both give `1/12` (isoscalar form is $\tfrac{1}{36}(u_V^p + d_V^p)$); ratio `36` **exact** |

---

## 5. Gamma Factory Feasibility, Pair-Production Dilution, and Monte Carlo Error Budget

Using Gamma Factory parameters from `arXiv:2106.06584v1` ($\omega_{\mathrm{GF}} \le 400\,\mathrm{MeV}$, $\gamma_p \le 7000$, $N_\gamma = 10^{15}\,\mathrm{s}^{-1}$ at IP, $N_p = 3\times 10^{10}$/bunch, $\sigma_{x,y} = 16\,\mu\mathrm{m}$, $P_\gamma \approx 1$) and the Donnachie–Landshoff parametrization $\sigma_{\mathrm{tot}}^{\gamma p}(s) = 67.7\,s^{0.0808} + 129.0\,s^{-0.4525}\,\mu\mathrm{b}$:

| Mode / Benchmark | Key Parameters | Rate / Luminosity | $\delta A_\gamma$ (stat) | Key Experimental Bottleneck |
| :--- | :--- | :--- | :---: | :--- |
| **Fixed-target $\mathrm{LH}_2$** ($\omega \approx 0.30\,\mathrm{GeV}$, $t = 10^6\,\mathrm{s}$) | $L = 100\,\mathrm{cm}$ ($0.112\,X_0$, att. `0.916319`), $\sigma_\Delta = 300\,\mu\mathrm{b}$ | $R_{\mathrm{had}} = 1.164\times 10^{12}\,\mathrm{Hz}$ | `9.27e-10` (tagged), `6.62e-9` (untagged) | Bethe–Heitler $e^+e^-$ pair dilution $B/S = 50$ ($\sim 15\,\mathrm{mb}$); helicity systematics $\lesssim 5\times 10^{-9}$ |
| **GF–LHC Collider** (box area, $t = 10^7\,\mathrm{s}$) | $\sqrt{s} = 102.516\,\mathrm{GeV}$, $\omega_{\mathrm{eq}} = 5.60\,\mathrm{TeV}$, $\sigma_{\mathrm{tot}} = 145.02\,\mu\mathrm{b}$ | $\mathcal{L} = 1.172\times 10^{31}\,\mathrm{cm}^{-2}\mathrm{s}^{-1}$ | `7.67e-6` | Needs `6.206 ab^-1` (**52,959 yr**) for $3\sigma$ at $A_\gamma=10^{-7}$ |
| **GF–LHC Collider** (Gaussian $4\pi\sigma^2$, $t = 10^7\,\mathrm{s}$) | same | $\mathcal{L} = 9.325\times 10^{29}\,\mathrm{cm}^{-2}\mathrm{s}^{-1}$ | `2.72e-5` | Needs `0.0621 ab^-1` for $3\sigma$ at $A_\gamma=10^{-6}$ |

### Derived-Error Sensitivity Propagation and Non-Circular Monte Carlo

The earlier draft included a Monte Carlo test that defined $I_{\mathrm{hi}}^{\mathrm{true}} = -(I_{\mathrm{low}}^{\mathrm{true}} + I_{\mathrm{mid}}^{\mathrm{true}})$ and typed in tiny placeholder collider bin errors (`1.50` and `2.00 pb`). **We withdraw that "null sum-rule closure" claim completely.** Instead, `verify.py` now derives every bin uncertainty directly from the Gamma Factory statistical rates above via $W_{\mathrm{bin}} = \int_{\omega_a}^{\omega_b} 2\sigma_{\mathrm{tot}}^{\gamma p}(\omega)\,\omega^{-1}\,d\omega$ and treats 1 Snowmass year ($10^7\,\mathrm{s}$) at baseline GF–LHC luminosity as a representative per-bin asymmetry error (a conservative lower bound neglecting energy-scan luminosity splits):

| Bin / Component | Weight $W_{\mathrm{bin}}$ [pb] | Derived $1\sigma$ Error (Box) [pb] | Derived $1\sigma$ Error (Gaussian $4\pi\sigma^2$) [pb] | Source / Scaling |
| :--- | :---: | :---: | :---: | :--- |
| Low `[0.15, 0.60] GeV` (stat) | `2.773e+08` (avg `100 ub`) | `0.2570` | `0.2570` | FT $\mathrm{LH}_2$, $10^6\,\mathrm{s}$ tagged ($\delta A = 9.27\times 10^{-10}$) |
| Low `[0.15, 0.60] GeV` (HC syst) | `2.773e+08` | `1.3863` | `1.3863` | Helicity-correlated $\sigma_{\mathrm{hc}} = 5\times 10^{-9}$ |
| Mid `[0.60, 10] GeV` (DL-integrated) | `7.838e+08` (avg `139.3 ub`) | **`6,012.34`** | **`21,313.19`** | 1 yr GF–LHC ($\delta A_{\mathrm{box}} = 7.67\times 10^{-6}$); const-`145.02 ub` gives `6,259.42` pb |
| High `[10, 5600] GeV` (DL-integrated) | `1.560e+09` (avg `123.3 ub`) | **`11,965.47`** | **`42,416.49`** | 1 yr GF–LHC ($\delta A_{\mathrm{box}} = 7.67\times 10^{-6}$); const-`145.02 ub` gives `14,078.71` pb |
| Tail `> 5600 GeV` ($\rho/\omega$ Regge) | `0.04572` $\times 2\sigma(5600)$ | `101.72` | `360.59` | Bound from $|\Delta\sigma(5600)|\le 2\sigma_{\mathrm{tot}}\delta A_{\mathrm{yr}}$ |
| **Combined quadrature $\sigma_{I,\mathrm{tot}}$** | — | **`13,391.46`** | **`47,471.47`** | Includes $\delta P/P = 1\%$ on `14.70 pb` (`0.147 pb`) |

To verify error propagation **without built-in cancellation**, a seeded 2000-trial Monte Carlo (`rng = np.random.default_rng(12292026)`) samples every component above 1-to-1 around an **independent, unbalanced** synthetic input ($I_{\mathrm{low}} = +14.701679\,\mathrm{pb}$, $I_{\mathrm{mid}} = 0$, $I_{\mathrm{hi}} = 0$, sum `+14.701679 pb` — **not** a closure test):

- Observed MC mean: **`-48.28 pb`** (standard error `294.03 pb`, consistent with injected `+14.70 pb`).
- Observed MC std: **`13,149.61 pb`** (matches derived analytic quadrature `13,391.46 pb` to `1.81%`).
- Empirical $3\sigma$ coverage around injected sum: **`0.997000`** (Gaussian expectation `0.9973`).
- Single-year signal-to-noise ratio at box luminosity: **`SNR = 1.10e-3`** ($\sigma_{I,\mathrm{tot}}$ is **`911×`** larger than `14.70 pb` in box mode and **`3,229×`** larger in Gaussian mode). Holding $\sigma_{\mathrm{hc}} = 5\times 10^{-9}$ and $\delta P/P = 1\%$ fixed, reaching $3\sigma$ ($\sigma_{I,\mathrm{tot}} = 4.90\,\mathrm{pb}$) on the integrated sum rule requires **`8.15e6 yr/bin`** at baseline box luminosity (even steeper than the `52,959 yr` single-energy estimate for $A_\gamma = 10^{-7}$ because of the $\ln(\omega_b/\omega_a)$ integration weights).

**Conclusion for PC-1229:** Measuring low-energy real-photon PV asymmetries ($A_\gamma \sim 10^{-7}$) in fixed-target mode ($\mathrm{LH}_2$ or $^{12}\mathrm{C}$) is **statistically straightforward** at the Gamma Factory (days–weeks), limited by hadronic tagging against Bethe–Heitler $e^+e^-$ pairs and beam-helicity systematics. Testing the full superconvergence integral at the `15 pb` ($O(\alpha G_F) \sim 10^{-7}$) scale in GF–LHC colliding mode, however, is **far beyond baseline parameters** (requiring roughly $10^6\text{–}10^7\times$ more luminosity-time than 1 yr/bin in box mode, plus theoretical resolution of any $C$-odd odderon contribution with $\alpha_O(0) \ge 1$).

---

## References

1. K. Kurek and L. Łukaszuk, *Superconvergence relations and parity violating analog of GDH sum rule*, Phys. Rev. C **70**, 065204 (2004), https://arxiv.org/abs/hep-ph/0402297v1, https://doi.org/10.1103/PhysRevC.70.065204
2. D. Budker et al., *Expanding Nuclear Physics Horizons with the Gamma Factory*, Ann. Phys. (Berlin) **534**, 2100284 (2022), https://arxiv.org/abs/2106.06584v1, https://doi.org/10.1002/andp.202100284
3. L. Łukaszuk, *Sum Rules for Parity Violating Compton Amplitudes*, Nucl. Phys. A **709**, 289–298 (2002), https://arxiv.org/abs/nucl-th/0207038v1, https://doi.org/10.1016/S0375-9474(02)01040-0
4. J.-W. Chen, T. D. Cohen, and C. W. Kao, *Parity Violation in Polarized-Gamma Proton Compton Scattering*, Phys. Rev. C **64**, 055206 (2001), https://arxiv.org/abs/nucl-th/0009031v1, https://doi.org/10.1103/PhysRevC.64.055206
5. P. F. Bedaque and M. J. Savage, *Parity Violation in $\gamma\vec{p}$ Compton Scattering*, Phys. Rev. C **62**, 018501 (2000), https://arxiv.org/abs/nucl-th/9909055v3, https://doi.org/10.1103/PhysRevC.62.018501
6. D. A. Dicus and R. Vega, *The Drell-Hearn Sum Rule at Order $\alpha^3$*, Phys. Lett. B **501**, 44–47 (2001), https://arxiv.org/abs/hep-ph/0011212v1, https://doi.org/10.1016/S0370-2693(01)00112-5
7. A. Abbasabadi and W. W. Repko, *Photons, neutrinos, and optical activity*, Phys. Rev. D **64**, 113007 (2001), https://arxiv.org/abs/hep-ph/0107166v1
8. C.-Y. Seng, M. Gorchtein, H. H. Patel, and M. J. Ramsey-Musolf, *Reduced Hadronic Uncertainty in the Determination of $V_{ud}$*, Phys. Rev. Lett. **121**, 241804 (2018), https://arxiv.org/abs/1807.10197v2, https://doi.org/10.1103/PhysRevLett.121.241804
9. C.-Y. Seng, M. Gorchtein, and M. J. Ramsey-Musolf, *Dispersive evaluation of the inner radiative correction in neutron and nuclear $\beta$ decay*, Phys. Rev. D **100**, 013001 (2019), https://arxiv.org/abs/1812.03352v2, https://doi.org/10.1103/PhysRevD.100.013001
10. D. Blyth et al. (NPDGamma Collaboration), *First Observation of P-odd $\gamma$ Asymmetry in Polarized Neutron Capture on Hydrogen*, Phys. Rev. Lett. **121**, 242002 (2018), https://doi.org/10.1103/PhysRevLett.121.242002
11. J.-W. Chen and X. Ji, *Measuring the P-odd pion-nucleon coupling $h_{\pi NN}^{(1)}$ in $\pi^+$-photoproduction near threshold*, Phys. Rev. Lett. **86**, 4239 (2001), https://doi.org/10.1103/PhysRevLett.86.4239
12. G. Altarelli, N. Cabibbo, and L. Maiani, *The Drell-Hearn sum rule and the lepton magnetic moment in the Weinberg model of weak and electromagnetic interactions*, Phys. Lett. B **40**, 415 (1972), https://doi.org/10.1016/0370-2693(72)90833-7
13. S. J. Brodsky, T. G. Rizzo, and I. Schmidt, *W anomalous moments and the polarization asymmetry zero in $\gamma e \to W\nu$*, Phys. Rev. D **52**, 4929 (1995), https://arxiv.org/abs/hep-ph/9505441, https://doi.org/10.1103/PhysRevD.52.4929
