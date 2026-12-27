#!/usr/bin/env python3
"""Independent verification suite for PC-1229:
Measurement of the real-photon parity-violating structure function F_3
and test of its superconvergence sum rule.

Dependencies: Python 3.13, sympy, mpmath, python-flint (Arb), numpy.
Note: python-flint 0.9.0 Arb exponentiation uses ** (never arb.pow).
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

import flint
import mpmath as mp
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent
mp.mp.dps = 80
flint.ctx.dps = 80

# ---------------------------------------------------------------------------
# Physical constants (PDG 2024 / CODATA 2022)
# ---------------------------------------------------------------------------
ALPHA = mp.mpf("1") / mp.mpf("137.035999177")
HBARC_GEV_FM = mp.mpf("0.1973269804")
GEV2_TO_PB = HBARC_GEV_FM**2 * mp.mpf("1e10")   # 1 fm^2 = 10 mb = 1e10 pb
GEV2_TO_UB = HBARC_GEV_FM**2 * mp.mpf("1e4")    # 1 fm^2 = 1e4 ub
M_P = mp.mpf("0.93827208816")
M_N = mp.mpf("0.93956542052")
M_AVG = (M_P + M_N) / 2
M_D = mp.mpf("1.87561294257")
M_PI = mp.mpf("0.13957039")
M_RHO = mp.mpf("0.77526")
M_W = mp.mpf("80.3692")
M_Z = mp.mpf("91.1876")
M_E = mp.mpf("0.00051099895069")
F_PI = mp.mpf("0.0924")
G_A = mp.mpf("1.2754")
MU_P = mp.mpf("2.7928473446")
MU_N = mp.mpf("-1.91304273")
MU_D_NM = mp.mpf("0.8574382338")
SIN2_TW = mp.mpf("0.23121")
G_F = mp.mpf("1.1663788e-5")

H1_NPDG = mp.mpf("2.6e-7")
H1_NPDG_STAT = mp.mpf("1.2e-7")
H1_NPDG_SYST = mp.mpf("0.2e-7")
H1_DDH_BEST = mp.mpf("4.6e-7")
H1_DDH_OLD = mp.mpf("5.0e-7")


def _arb_check_close(name: str, got: flint.arb, expected_str: str, rel_tol: str = "1e-12") -> None:
    exp_val = flint.arb(expected_str)
    diff = abs(got - exp_val)
    scale = max(abs(exp_val), flint.arb("1e-30"))
    if not (diff <= flint.arb(rel_tol) * scale):
        raise ValueError(f"{name} mismatch: got={got}, expected={expected_str}")


def _float_check_close(name: str, got: float, expected: float, rel_tol: float = 1e-10, abs_tol: float = 1e-12) -> None:
    if not math.isfinite(got) or not math.isfinite(expected):
        raise ValueError(f"{name} non-finite: got={got}, expected={expected}")
    if abs(got - expected) > max(abs_tol, rel_tol * abs(expected)):
        raise ValueError(f"{name} mismatch: got={got:.15g}, expected={expected:.15g}")


def verify_manifest(manifest_path: Path) -> int:
    if not manifest_path.exists():
        raise ValueError("manifest.json missing")
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    if data.get("schema") != "pc-manifest/1":
        raise ValueError(f"manifest schema mismatch: {data.get('schema')}")
    if data.get("problem") != "PC-001229":
        raise ValueError(f"manifest problem mismatch: {data.get('problem')}")
    files = data.get("files", {})
    if not files:
        raise ValueError("manifest files empty")
    for rel, meta in sorted(files.items()):
        p = ROOT / rel
        if not p.exists():
            raise ValueError(f"manifest missing file: {rel}")
        raw = p.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if len(raw) != meta["bytes"]:
            raise ValueError(f"manifest byte mismatch for {rel}: {len(raw)} != {meta['bytes']}")
        if digest != meta["sha256"]:
            raise ValueError(f"manifest sha256 mismatch for {rel}")
    return len(files)


# ---------------------------------------------------------------------------
# Theorem 1: QFT kinematics, symmetry, optical theorem, partial fractions, Regge
# ---------------------------------------------------------------------------
def verify_theorem1(certs: dict[str, Any]) -> dict[str, Any]:
    # 1a. Exact forward Compton tensor gauge invariance & crossing antisymmetry
    q0, q3, M, T3 = sp.symbols("q0 q3 M T3", real=True)
    # 4D Levi-Civita tensor with eps^{0123} = +1
    def lc4(a: int, b: int, c: int, d: int) -> int:
        idx = [a, b, c, d]
        if len(set(idx)) < 4:
            return 0
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if idx[i] > idx[j])
        return 1 if inv % 2 == 0 else -1

    q = [q0, 0, 0, q3]
    P = [M, 0, 0, 0]
    g_dn = [1, -1, -1, -1]
    # T^{mu nu} = -i / (2 P.q) * eps^{mu nu rho sigma} q_rho P_sigma * T3
    Pq = M * q0
    T = sp.zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            s = 0
            for rho in range(4):
                for sig in range(4):
                    e = lc4(mu, nu, rho, sig)
                    if e != 0:
                        s += e * (g_dn[rho] * q[rho]) * (g_dn[sig] * P[sig])
            T[mu, nu] = -sp.I * s * T3 / (2 * Pq)
    # Gauge invariance q_mu T^{mu nu} = 0 and T^{mu nu} q_nu = 0
    for nu in range(4):
        assert sp.simplify(sum(g_dn[mu] * q[mu] * T[mu, nu] for mu in range(4))) == 0
        assert sp.simplify(sum(T[nu, mu] * g_dn[mu] * q[mu] for mu in range(4))) == 0
    # Antisymmetry T^{mu nu} = -T^{nu mu}
    assert sp.simplify(T + T.T) == sp.zeros(4, 4)
    # Circular polarization contraction for photon along +z (q3 = q0 = omega)
    ep = sp.Matrix([0, -1, -sp.I, 0]) / sp.sqrt(2)
    em = sp.Matrix([0, 1, -sp.I, 0]) / sp.sqrt(2)
    # Contraction eps_mu^* T^{mu nu} eps_nu (with lower indices g_dn)
    def contract(ev: sp.Matrix) -> sp.Expr:
        val = 0
        for mu in range(4):
            for nu in range(4):
                val += g_dn[mu] * sp.conjugate(ev[mu]) * T[mu, nu] * g_dn[nu] * ev[nu]
        return sp.simplify(val.subs(q3, q0))
    cp, cm = contract(ep), contract(em)
    # Exact projection onto helicity difference xi = +-1
    assert sp.simplify(cp - T3 / 2) == 0, f"cp={cp}"
    assert sp.simplify(cm + T3 / 2) == 0, f"cm={cm}"

    # 1b. Exact partial-fraction identity linking Eq. (1.1) and Lukaszuk Eq. (1.23)
    w, wp = sp.symbols("w wp", positive=True)
    pf_diff = sp.simplify(wp / (wp**2 - w**2) - w**2 / (wp * (wp**2 - w**2)) - 1 / wp)
    assert pf_diff == 0

    # 1c. Exact forward projection of CCK PV amplitude (super.tex Eq. 4.1)
    k = sp.Matrix([0, 0, 1])
    ep3 = sp.Matrix([-1, -sp.I, 0]) / sp.sqrt(2)
    em3 = sp.Matrix([1, -sp.I, 0]) / sp.sqrt(2)
    F1, F2, F3, F4 = sp.symbols("F1 F2 F3 F4")
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    def sdot(v: sp.Matrix) -> sp.Matrix:
        return s1 * v[0] + s2 * v[1] + s3 * v[2]
    def tpv(ei: sp.Matrix, ef_star: sp.Matrix) -> sp.Matrix:
        return (
            F1 * sdot(2 * k) * ei.dot(ef_star)
            - F2 * (sdot(ef_star) * k.dot(ei) + sdot(ei) * k.dot(ef_star))
            - F3 * k.dot(ef_star) * k.dot(ei) * sdot(2 * k)
            - sp.I * F4 * (ei.cross(ef_star)).dot(2 * k) * sp.eye(2)
        )
    Mpp = tpv(ep3, ep3.conjugate())
    Mmm = tpv(em3, em3.conjugate())
    f_tg = sp.simplify((Mpp[0, 0] + Mmm[0, 0]) / 2)
    f_gam = sp.simplify((Mpp[0, 0] + Mpp[1, 1]) / 2)
    assert sp.simplify(f_tg - 2 * F1) == 0
    assert sp.simplify(f_gam + 2 * F4) == 0

    # Also verify k'.eps_f* = 0 identically (catching super.tex line 364 typo)
    th = sp.Symbol("th", real=True)
    kp = sp.Matrix([sp.sin(th), 0, sp.cos(th)])
    ef_p = sp.Matrix([sp.cos(th), sp.I, -sp.sin(th)]) / sp.sqrt(2)
    assert sp.simplify(kp.dot(ef_p)) == 0
    assert sp.simplify(k.dot(ef_p) + sp.sin(th) / sp.sqrt(2)) == 0

    # 1d. Exact optical-theorem mapping to arXiv:2106.06584 Eq. (2183)
    # sigma(xi, h) = (8 pi^2 alpha / (s - M^2)) [F1 - 2 h xi g1 + (xi/2) F3 + 2 h g5]
    # Averaging over h = +-1/2 gives sigma(+1) - sigma(-1) = 8 pi^2 alpha F3 / (s - M^2) = 4 pi^2 alpha F3 / (M omega)
    # Check weight ratio: (dsigma/omega) domega = (4 pi^2 alpha / M) * (F3 / omega^2) domega = 8 pi^2 alpha * (F3 / (s-M^2)^2) ds
    alpha_s, Ms, ws_, ss_ = sp.symbols("alpha M w s", positive=True)
    lhs = (8 * sp.pi**2 * alpha_s / (ss_ - Ms**2)) / ws_ * (ss_ - Ms**2) / (2 * Ms)
    lhs_sub = sp.simplify(lhs.subs(ss_, Ms**2 + 2 * Ms * ws_))
    assert sp.simplify(lhs_sub - 4 * sp.pi**2 * alpha_s / (Ms * ws_)) == 0

    # 1e. Exact Regge-tail integrals (Arb certified)
    alpha_rho = flint.arb(certs["thm1_alpha_rho"])
    _arb_check_close("thm1_alpha_rho", alpha_rho, "0.55")
    # For Delta sigma(w) = c * (w/w0)^{alpha - 1}, int_{wmax}^Lambda dw/w * c*(w/w0)^{a-1}
    # Compare wmax = 5600 GeV (GF-LHC sqrt(s)=102.5 GeV) and w0 = 1 GeV
    wmax_a = flint.arb("5600")
    lam_a = flint.arb("1e8")
    rho_tail_factor = (wmax_a ** (alpha_rho - flint.arb(1))) / (flint.arb(1) - alpha_rho)
    _arb_check_close("thm1_rho_tail_factor_5600", rho_tail_factor, certs["thm1_rho_tail_factor_5600"], "1e-10")
    # Simple-pole odderon (alpha=1): ln(Lambda / wmax)
    odd_log1 = (lam_a / wmax_a).log()
    # Maximal odderon (ln w): 0.5 * (ln(Lambda)^2 - ln(wmax)^2)
    odd_log2 = flint.arb("0.5") * (lam_a.log() ** 2 - wmax_a.log() ** 2)
    # Cross-check against mpmath 80-dps numerical quadrature for rho trajectory
    mp_rho_tail = mp.quad(lambda u: mp.exp(-(1 - mp.mpf("0.55")) * u), [mp.log(5600), mp.inf])
    if abs(float(rho_tail_factor) - float(mp_rho_tail)) > 1e-13:
        raise ValueError("Regge rho tail quadrature mismatch")
    # Check superconvergence condition holds iff alpha < 1 for pure power-law Regge pole
    sr_regge_ok = bool(alpha_rho < flint.arb(1)) and bool(odd_log1 > flint.arb(9)) and bool(odd_log2 > flint.arb(100))
    if not sr_regge_ok:
        raise ValueError("Regge convergence/divergence classification failed")

    # 1f. Check C, P, CP, T symmetry quantum numbers (encoding +1/-1)
    # EM current J_mu: P=-1 (spatial), C=-1. Weak L_W (PV, CP-even): P=-1, C=-1, CP=+1.
    # Pure EM forward Compton T{J J}: P_op=+1, C_op=+1 -> odderon (C=-1) forbidden by Furry.
    # Weak-inserted T{J J L_W}: P_op=-1, C_op=-1, CP_op=+1 -> matches C=-1, P=-1 vector-like odderon!
    c_pure_em = (-1) * (-1)
    c_weak_em = c_pure_em * (-1)
    p_weak_em = (+1) * (-1)
    cp_weak_em = c_weak_em * p_weak_em
    assert (c_pure_em, c_weak_em, p_weak_em, cp_weak_em) == (1, -1, -1, 1)

    return {
        "thm1_tensor_gauge_crossing_ok": True,
        "thm1_partial_fraction_ok": True,
        "thm1_cck_forward_proj_ok": True,
        "thm1_kprime_eps_bug_confirmed": True,
        "thm1_odderon_c_parity_allowed": (c_weak_em == -1 and p_weak_em == -1 and cp_weak_em == 1),
        "thm1_rho_tail_factor_5600": round(float(rho_tail_factor), 10),
        "thm1_odderon_log_div_1e8": round(float(odd_log1), 6),
        "thm1_odderon_log2_div_1e8": round(float(odd_log2), 6),
    }


# ---------------------------------------------------------------------------
# Theorem 2: First-principles EW cross sections, superconvergence, anomalies
# ---------------------------------------------------------------------------
def _build_weyl():
    s0 = np.eye(2, dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    z2 = np.zeros((2, 2), dtype=complex)
    gam = np.array([
        np.block([[z2, s0], [s0, z2]]),
        np.block([[z2, s1], [-s1, z2]]),
        np.block([[z2, s2], [-s2, z2]]),
        np.block([[z2, s3], [-s3, z2]]),
    ])
    gam5 = np.block([[-s0, z2], [z2, s0]])
    metric = np.array([1.0, -1.0, -1.0, -1.0])
    gam_dn = metric[:, None, None] * gam
    pl = 0.5 * (np.eye(4) - gam5)
    pr = 0.5 * (np.eye(4) + gam5)
    return gam, gam_dn, gam[0], metric, pl, pr


def verify_theorem2(certs: dict[str, Any]) -> dict[str, Any]:
    gam, gam_dn, g0n, metric, pl, pr = _build_weyl()
    I4 = np.eye(4, dtype=complex)

    def slash_b(p: np.ndarray) -> np.ndarray:
        return np.einsum("ni,i,iab->nab", p, metric, gam)

    def dot_b(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        return np.einsum("i,ni,ni->n", metric, a, b)

    def proj_u_b(p: np.ndarray, h: float) -> np.ndarray:
        E, px, py, pz = p[:, 0], p[:, 1], p[:, 2], p[:, 3]
        pm = np.sqrt(px * px + py * py + pz * pz)
        safe = np.where(pm > 1e-15, pm, 1.0)
        ct = np.where(pm > 1e-15, np.clip(pz / safe, -1.0, 1.0), 1.0)
        th = np.arccos(ct)
        phi = np.arctan2(py, px)
        if h > 0:
            xi = np.stack([np.cos(0.5 * th), np.sin(0.5 * th) * np.exp(1j * phi)], axis=-1)
        else:
            xi = np.stack([-np.sin(0.5 * th) * np.exp(-1j * phi), np.cos(0.5 * th)], axis=-1)
        u = np.concatenate([
            np.sqrt(np.maximum(0.0, E - 2 * h * pm))[:, None] * xi,
            np.sqrt(np.maximum(0.0, E + 2 * h * pm))[:, None] * xi,
        ], axis=-1)
        return np.einsum("na,nb->nab", u, u.conj() @ g0n)

    def pol_eps(hg: int) -> np.ndarray:
        if hg == 1:
            return np.array([0.0, -1 / math.sqrt(2), -1j / math.sqrt(2), 0.0])
        return np.array([0.0, 1 / math.sqrt(2), -1j / math.sqrt(2), 0.0])

    def v_aww(k1: np.ndarray, k2: np.ndarray, k3: np.ndarray, dk: float = 0.0) -> np.ndarray:
        g = np.diag(metric)
        return (
            np.einsum("bc,na->nabc", g, k2 - k3)
            + np.einsum("ca,nb->nabc", g, k3 - k1)
            + np.einsum("ab,nc->nabc", g, k1 - k2)
            + dk * (np.einsum("ca,nb->nabc", g, -k1) + np.einsum("ab,nc->nabc", g, k1))
        )

    def sq_w(Ms: np.ndarray, K: np.ndarray, M: float, Pin: np.ndarray, Pout: np.ndarray) -> np.ndarray:
        Psum = -np.diag(metric)[None, :, :] + np.einsum("nm,nk->nmk", K, K) / (M * M)
        Mbar = np.einsum("ac,nmcd,db->nmab", g0n, Ms.conj().swapaxes(-1, -2), g0n)
        T = np.einsum("nab,nmbc,ncd,nkda->nmk", Pout, Ms, Pin, Mbar)
        return np.einsum("nmk,nmk->n", Psum, T).real

    def kl_p(x: mp.mpf, y: mp.mpf) -> mp.mpf:
        return mp.sqrt(1 + x**2 + y**2 - 2 * (x + y + x * y))

    def kl_l(x: mp.mpf, y: mp.mpf) -> mp.mpf:
        p = kl_p(x, y)
        return mp.log((1 + x + y + p) / (1 + x + y - p))

    def kl_lc(x: mp.mpf, y: mp.mpf) -> mp.mpf:
        # Corrected u-channel collinear log: L(x, -y) with P(x, y)
        p = kl_p(x, y)
        return mp.log((1 + x - y + p) / (1 + x - y - p))

    def kl_pf(x: float, y: float) -> float:
        return math.sqrt(1 + x * x + y * y - 2 * (x + y + x * y))

    def kl_lcf(x: float, y: float) -> float:
        p = kl_pf(x, y)
        return math.log((1 + x - y + p) / (1 + x - y - p))

    def make_ugrid(n: int = 128) -> tuple[np.ndarray, np.ndarray]:
        xs, ws = np.polynomial.legendre.leggauss(n)
        return xs + 1.0, ws

    u_g, wu_g = make_ugrid(128)

    def cms_u(s: float, m1: float, m2: float, M: float, u_arr: np.ndarray):
        N = len(u_arr)
        sq = math.sqrt(s)
        wi = (s - m1 * m1) / (2 * sq)
        E1 = (s + m1 * m1) / (2 * sq)
        lam = s * s + m2**4 + M**4 - 2 * (s * m2 * m2 + s * M * M + m2 * m2 * M * M)
        po = math.sqrt(max(0.0, lam)) / (2 * sq)
        EK = (s + M * M - m2 * m2) / (2 * sq)
        E2 = (s + m2 * m2 - M * M) / (2 * sq)
        z = u_arr - 1.0
        st = np.sqrt(u_arr * (2.0 - u_arr))
        q = np.broadcast_to([wi, 0.0, 0.0, wi], (N, 4)).copy()
        p1 = np.broadcast_to([E1, 0.0, 0.0, -wi], (N, 4)).copy()
        K = np.stack([np.full(N, EK), po * st, np.zeros(N), po * z], axis=-1)
        p2 = np.stack([np.full(N, E2), -po * st, np.zeros(N), -po * z], axis=-1)
        um2 = -2.0 * wi * (m2 * m2 / (E2 + po) + po * u_arr)
        tmM = -2.0 * wi * (M * M / (EK + po) + po * (2.0 - u_arr))
        return q, p1, K, p2, tmM, um2

    def eval_gnwe_ward_and_dp(s: float, m1: float, m2: float, u_arr: np.ndarray, wu_arr: np.ndarray, dk: float = 0.0):
        q, p1, K, p2, tmM, um2 = cms_u(s, m1, m2, 1.0, u_arr)
        pv = K - q
        pu = p1 - K
        spu = slash_b(pu) + m2 * I4
        spv = slash_b(pv)
        # Ward check with eps = q at first point
        q0 = q[:1]
        sq0 = slash_b(q0)
        Mu0 = -np.einsum("nab,nbc,mcd,de->nmae", sq0, spu[:1], gam_dn, pl) / um2[:1, None, None, None]
        Vb0 = np.einsum("a,na,nabm,m->nbm", metric, q0, v_aww(q0, pv[:1], -K[:1], dk), metric)
        Gp0 = np.einsum("nbcd,de->nbce", -gam_dn[None, :, :, :] + np.einsum("nb,b,ncd->nbcd", pv[:1], metric, spv[:1]), pl)
        Mt0 = np.einsum("nbm,nbce->nmce", Vb0, Gp0) / tmM[:1, None, None, None]
        ward = float(abs(sq_w(Mu0 - Mt0, K[:1], 1.0, proj_u_b(p1[:1], -0.5), slash_b(p2[:1]) + m2 * I4)[0]))
        r = 1.0 / s
        re = m2 * m2 / s
        rn = m1 * m1 / s
        pref = 0.5 * r * kl_pf(re, r) / (1.0 - rn)
        out = {}
        for hl in [+0.5, -0.5]:
            vals = []
            for hg in [+1, -1]:
                eps = np.broadcast_to(pol_eps(hg), (len(u_arr), 4))
                seps = slash_b(eps)
                Mu = -np.einsum("nab,nbc,mcd,de->nmae", seps, spu, gam_dn, pl) / um2[:, None, None, None]
                Vb = np.einsum("a,na,nabm,m->nbm", metric, eps, v_aww(q, pv, -K, dk), metric)
                Gp = np.einsum("nbcd,de->nbce", -gam_dn[None, :, :, :] + np.einsum("nb,b,ncd->nbcd", pv, metric, spv), pl)
                Mt = np.einsum("nbm,nbce->nmce", Vb, Gp) / tmM[:, None, None, None]
                vals.append(pref * float(np.sum(wu_arr * sq_w(Mu - Mt, K, 1.0, proj_u_b(p1, hl), slash_b(p2) + m2 * I4))))
            out[hl] = vals[0] - vals[1]
        return ward, out[+0.5], out[-0.5]

    # 2a. Check massive neutrino dp != 0 and Ward identity for gamma+nu -> W+e-
    ward_gnwe, dp_massive_nu, dm_massive_nu = eval_gnwe_ward_and_dp(10.0, 0.1, 0.2, u_g, wu_g, dk=0.0)
    if ward_gnwe > 1e-12:
        raise ValueError(f"gnWe Ward violation: {ward_gnwe}")
    _float_check_close("thm2_gnwe_massive_nu_dp", dp_massive_nu, float(certs["thm2_gnwe_massive_nu_dp"]), 1e-6)
    if abs(dp_massive_nu) < 1e-4:
        raise ValueError("Massive neutrino Delta sigma_+ unexpectedly vanished")

    # 2b. Check exact b->0 limit of gnWe against repaired formula 24 r P - 8 r (1-r) L - 4 r (1-2r) L_coll
    b_small = 1e-5
    eps_s = b_small * 0.2 / (0.8**2)
    xs_l, ws_l = np.polynomial.legendre.leggauss(48)
    tmax = math.log(1.0 + 2.0 / eps_s)
    t_l = 0.5 * tmax * (xs_l + 1.0)
    u_l = eps_s * np.expm1(t_l)
    wu_l = 0.5 * tmax * ws_l * eps_s * np.exp(t_l)
    _, _, dm_gnwe_r02 = eval_gnwe_ward_and_dp(5.0, 0.0, math.sqrt(b_small), u_l, wu_l, dk=0.0)
    re02 = b_small * 0.2
    p02, lp02, lc02 = kl_pf(re02, 0.2), float(kl_l(mp.mpf(re02), mp.mpf("0.2"))), kl_lcf(re02, 0.2)
    dm_gnwe_formula = 24 * 0.2 * p02 - 8 * 0.2 * 0.8 * lp02 - 4 * 0.2 * 0.6 * lc02
    gnwe_b1e5_err = abs(dm_gnwe_r02 - dm_gnwe_formula)
    if gnwe_b1e5_err > 5e-4:
        raise ValueError(f"gnWe b=1e-5 formula mismatch: {gnwe_b1e5_err}")

    # 2c. Exact SymPy proofs of superconvergence for gnWe (m->0) and geZe (m->0) and genW (exact dk)
    r_s, b_s = sp.symbols("r b", positive=True)
    dk_s = sp.Symbol("dk", real=True)
    eps_s_sym = sp.Symbol("eps", positive=True)
    lm_lim = 2 * sp.log(1 - r_s) - sp.log(r_s) - sp.log(b_s)

    gnwe_true_expr = 24 * r_s * (1 - r_s) - 8 * r_s * (1 - r_s) * sp.log(1 / r_s) - 4 * r_s * (1 - 2 * r_s) * lm_lim
    I_gnwe_sym = sp.simplify(sp.integrate(gnwe_true_expr / r_s, (r_s, 0, 1)))
    if I_gnwe_sym != 0:
        raise ValueError(f"gnWe symbolic SR != 0: {I_gnwe_sym}")

    # As-printed KL Eq. (9.6) at rn=re=0 gives -4.0 (NOT 0!)
    kl96_printed_I = mp.quad(
        lambda r: (-24 * r * (1 - r) + (4 * r * (1 - 2 * r) + 8 * r * (1 - r)) * mp.log(1 / r)) / r,
        [0, mp.mpf("0.5"), 1],
    )
    _float_check_close("thm2_kl96_printed_integral", float(kl96_printed_I), float(certs["thm2_kl96_printed_integral"]), 1e-12)

    # Also check KL Eq. (9.6) if only L(-re,rw) -> L(re,-rw): coefficient of ln(1/b) is -8 int_0^1 (1-r) dr = -4 != 0!
    kl96_lnb_coeff = sp.simplify(sp.integrate(-8 * (1 - r_s), (r_s, 0, 1)))
    if kl96_lnb_coeff != -4:
        raise ValueError(f"KL96 ln(1/b) coeff mismatch: {kl96_lnb_coeff}")

    # geZe (m_e -> 0) exact symbolic proof
    geze_true_expr = r_s * ((1 - r_s) * (5 + 3 * r_s) - 2 * (1 - 2 * r_s) * lm_lim)
    I_geze_sym = sp.simplify(sp.integrate(geze_true_expr / r_s, (r_s, 0, 1)))
    if I_geze_sym != 0:
        raise ValueError(f"geZe symbolic SR != 0: {I_geze_sym}")

    # As-printed KL Eq. (9.8) kinematic integral at r_e=0 gives +2.0 (NOT 0!)
    kl98_printed_I = mp.quad(
        lambda r: (mp.mpf("0.5") * (5 + 3 * r) * (1 - r) + (1 - 2 * r) * mp.log(1 / r)),
        [0, mp.mpf("0.5"), 1],
    )
    _float_check_close("thm2_kl98_printed_integral", float(kl98_printed_I), float(certs["thm2_kl98_printed_integral"]), 1e-12)

    # 2d. Finite-m_e exact Feynman vs repaired KL Eq. (9.8) (machine precision ~1e-14)
    s2w_f = float(SIN2_TW)
    beta_mp = 4 * SIN2_TW * (1 - 2 * SIN2_TW)
    delta_mp = 1 - 4 * SIN2_TW

    def eval_geze_exact(r: float, b: float, hl: float):
        s = 1.0 / r
        m = math.sqrt(b)
        q, p1, K, p2, tmM, um2 = cms_u(s, m, m, 1.0, u_g)
        psv = q + p1
        puv = p1 - K
        ss = dot_b(psv, psv)
        gz = (-(1 - 2 * s2w_f)) * pl + (2 * s2w_f) * pr
        sps = slash_b(psv) + m * I4
        spu = slash_b(puv) + m * I4
        gmuz = np.einsum("mab,bc->mac", gam_dn, gz)
        pref = 0.25 * r * kl_pf(b * r, r) / (1.0 - b * r)
        # Ward check
        sq0 = slash_b(q[:1])
        mw = (
            np.einsum("mac,ncd,nde->nmae", gmuz, sps[:1], sq0) / (ss[:1] - m * m)[:, None, None, None]
            + np.einsum("nab,nbc,mcd->nmad", sq0, spu[:1], gmuz) / um2[:1, None, None, None]
        )
        ward = float(abs(sq_w(mw, K[:1], 1.0, proj_u_b(p1[:1], hl), slash_b(p2[:1]) + m * I4)[0]))
        vals = []
        for hg in [+1, -1]:
            eps = np.broadcast_to(pol_eps(hg), (len(u_g), 4))
            seps = slash_b(eps)
            ms_c = np.einsum("mac,ncd,nde->nmae", gmuz, sps, seps) / (ss - m * m)[:, None, None, None]
            mu_c = np.einsum("nab,nbc,mcd->nmad", seps, spu, gmuz) / um2[:, None, None, None]
            vals.append(pref * float(np.sum(wu_g * sq_w(ms_c + mu_c, K, 1.0, proj_u_b(p1, hl), slash_b(p2) + m * I4))))
        return ward, vals[0] - vals[1]

    def kl98_repaired_val(r_mp: mp.mpf, b_mp: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
        re = b_mp * r_mp
        rz = r_mp
        p = kl_p(re, rz)
        lc = kl_lc(re, rz)
        w1p = mp.mpf("0.5") * (
            -re**3 + re**2 * (6 + rz * (beta_mp + delta_mp))
            + re * (7 + rz**2 * (1 - beta_mp - delta_mp) - rz * (1 + 2 * beta_mp + 2 * delta_mp))
            - rz * (5 + 3 * rz) * (1 - beta_mp - delta_mp)
        )
        w2p = 5 * re**2 + re * (1 - rz * (3 - beta_mp - delta_mp)) - rz * (1 - 2 * rz) * (1 - beta_mp - delta_mp)
        w1m = mp.mpf("0.5") * (
            re**3 - re**2 * (6 + rz * (beta_mp - delta_mp))
            - re * (7 + mp.mpf("0.5") * rz**2 * (1 + delta_mp)**2 - rz * (1 + 2 * beta_mp - 2 * delta_mp))
            + mp.mpf("0.5") * rz * (5 + 3 * rz) * (1 + delta_mp)**2
        )
        w2m = -5 * re**2 - re * (1 - rz * (3 - beta_mp + delta_mp)) + mp.mpf("0.5") * rz * (1 - 2 * rz) * (1 + delta_mp)**2
        return (w1p * p - w2p * lc) / (1 - re)**2, (w1m * p - w2m * lc) / (1 - re)**2

    w_zp, ex_zp = eval_geze_exact(0.5, 0.04, +0.5)
    w_zm, ex_zm = eval_geze_exact(0.5, 0.04, -0.5)
    rep_zp, rep_zm = kl98_repaired_val(mp.mpf("0.5"), mp.mpf("0.04"))
    geze_rep_err = max(abs(ex_zp - float(rep_zp)), abs(ex_zm - float(rep_zm)))
    if max(w_zp, w_zm) > 1e-13 or geze_rep_err > 1e-12:
        raise ValueError(f"geZe repaired check failed: ward={max(w_zp, w_zm)}, err={geze_rep_err}")

    # 80-dps mpmath proof that repaired KL Eq. (9.8) integrates to 0 at finite m_e/M_Z
    b04 = mp.mpf("0.04")
    xmax04 = 1 / (1 + mp.sqrt(b04))**2
    I_geze_rep_p = mp.quad(lambda r: kl98_repaired_val(r, b04)[0] / (r * (1 - b04 * r)), [0, xmax04 / 2, xmax04])
    I_geze_rep_m = mp.quad(lambda r: kl98_repaired_val(r, b04)[1] / (r * (1 - b04 * r)), [0, xmax04 / 2, xmax04])
    if max(abs(I_geze_rep_p), abs(I_geze_rep_m)) > mp.mpf("1e-45"):
        raise ValueError(f"geZe repaired 80-dps integral nonzero: {I_geze_rep_p}, {I_geze_rep_m}")

    # 2e. gamma+e -> W^- + nu exact SM & anomalous kappa_W = 1 + dk reproduction
    # Reproduces Brodsky, Rizzo & Schmidt, Phys. Rev. D 52, 4929 (1995) [hep-ph/9505441v1],
    # Eqs. (3), (4), and (8) at lambda = 0, with x = s/M_W^2 = 1/eps and factor 8 normalization
    # (BRS Eq. (2): sigma = (1-P)(sigma_un + xi sigma_pol) -> Delta sigma_- = 4 sigma_pol = (tilde_sigma/2) f_genw).
    def eval_genw_exact(r: float, m1: float, hl: float, dk: float = 0.0):
        s = 1.0 / r
        q, p1, K, p2, tmM, _ = cms_u(s, m1, 0.0, 1.0, u_g)
        psv = q + p1
        pv = K - q
        ss = dot_b(psv, psv)
        sps = slash_b(psv) + m1 * I4
        spv = slash_b(pv)
        gmul = np.einsum("mab,bc->mac", gam_dn, pl)
        pref = 0.5 * r * kl_pf(r, 0.0) / (1.0 - m1 * m1 / s)
        # Ward check
        sq0 = slash_b(q[:1])
        ms0 = -np.einsum("mac,ncd,nde->nmae", gmul, sps[:1], sq0) / (ss[:1] - m1 * m1)[:, None, None, None]
        vb0 = np.einsum("a,na,namb,m->nbm", metric, q[:1], v_aww(q[:1], -K[:1], pv[:1], dk), metric)
        gp0 = np.einsum("nbcd,de->nbce", -gam_dn[None, :, :, :] + np.einsum("nb,b,ncd->nbcd", pv[:1], metric, spv[:1]), pl)
        mt0 = np.einsum("nbm,nbce->nmce", vb0, gp0) / tmM[:1, None, None, None]
        ward = float(abs(sq_w(ms0 - mt0, K[:1], 1.0, proj_u_b(p1[:1], hl), slash_b(p2[:1]))[0]))
        vals = []
        for hg in [+1, -1]:
            eps = np.broadcast_to(pol_eps(hg), (len(u_g), 4))
            seps = slash_b(eps)
            ms_c = -np.einsum("mac,ncd,nde->nmae", gmul, sps, seps) / (ss - m1 * m1)[:, None, None, None]
            vb = np.einsum("a,na,namb,m->nbm", metric, eps, v_aww(q, -K, pv, dk), metric)
            gp = np.einsum("nbcd,de->nbce", -gam_dn[None, :, :, :] + np.einsum("nb,b,ncd->nbcd", pv, metric, spv), pl)
            mt = np.einsum("nbm,nbce->nmce", vb, gp) / tmM[:, None, None, None]
            vals.append(pref * float(np.sum(wu_g * sq_w(ms_c - mt, K, 1.0, proj_u_b(p1, hl), slash_b(p2)))))
        return ward, vals[0] - vals[1]

    genw_dm_expr = (
        -sp.Rational(3, 4) * dk_s**2 * (1 - r_s)
        + (26 + 12 * dk_s - sp.Rational(1, 4) * dk_s**2) * r_s * (1 - r_s)
        + 6 * r_s**2 * (1 - r_s)
        + (-8 - 4 * dk_s + dk_s**2) * r_s * sp.log(1 / r_s)
        + (-24 - 8 * dk_s) * r_s**2 * sp.log(1 / r_s)
    )
    # Cross-check exact formula against Feynman calculation at r=0.25, dk in {0, 1, -1, 0.5}
    genw_dk_err = 0.0
    for dk_v in [0.0, 1.0, -1.0, 0.5]:
        w_gw, ex_gw = eval_genw_exact(0.25, 0.0, -0.5, dk=dk_v)
        th_gw = float(genw_dm_expr.subs({r_s: sp.Rational(1, 4), dk_s: sp.Rational(str(dk_v))}).evalf(30))
        if w_gw > 1e-13:
            raise ValueError(f"genW Ward failed at dk={dk_v}: {w_gw}")
        genw_dk_err = max(genw_dk_err, abs(ex_gw - th_gw))
    if genw_dk_err > 1e-11:
        raise ValueError(f"genW anomalous-kappa formula mismatch: {genw_dk_err}")

    I_genw_eps = sp.expand(sp.integrate(genw_dm_expr / r_s, (r_s, eps_s_sym, 1)))
    I_genw_sm = sp.limit(I_genw_eps.subs(dk_s, 0), eps_s_sym, 0)
    I_genw_lin = sp.limit(I_genw_eps.coeff(dk_s, 1), eps_s_sym, 0)
    I_genw_dk2 = sp.expand(I_genw_eps.coeff(dk_s, 2))
    expected_dk2 = sp.Rational(3, 4) * sp.log(eps_s_sym) + sp.Rational(13, 8) - sp.Rational(3, 2) * eps_s_sym + eps_s_sym * sp.log(eps_s_sym) - eps_s_sym**2 / 8
    if I_genw_sm != 0 or I_genw_lin != 0 or sp.simplify(I_genw_dk2 - expected_dk2) != 0:
        raise ValueError(f"genW SR check failed: sm={I_genw_sm}, lin={I_genw_lin}, dk2={I_genw_dk2}")

    # Regression check against hep-ph/9505441v1 (Brodsky, Rizzo & Schmidt 1995) Eqs. (3)-(4) and (8) at lambda=0
    brs_norm = int(certs["thm2_brs95_norm_factor"])
    x_s = sp.Symbol("x", positive=True)
    T1_brs = -24 - 80 * x_s + 104 * x_s**2 - 32 * x_s * (3 + x_s) * sp.log(x_s)
    T2_brs = x_s + 2 * x_s**2 - 3 * x_s**3 + 4 * x_s**2 * sp.log(x_s)
    T3_brs = 48 * x_s * (1 - x_s) + 16 * x_s * (2 + x_s) * sp.log(x_s)
    brs_sig_pol = (T1_brs + dk_s**2 * T2_brs - dk_s * T3_brs) / (32 * x_s**3)
    if sp.simplify(genw_dm_expr - brs_norm * brs_sig_pol.subs(x_s, 1 / r_s)) != 0:
        raise ValueError(f"thm2_brs95_norm_factor mismatch: {brs_norm} fails BRS Eq.(3) equivalence")
    xm_s = 1 / eps_s_sym
    brs_eq8_lam0 = (
        dk_s**2 * (13 - 6 * sp.log(xm_s) - 8 * sp.log(xm_s) / xm_s)
        + 64 * (sp.log(xm_s) / xm_s) * (1 + dk_s / 2)
    ) / 64
    brs_diff = sp.expand(I_genw_eps - brs_norm * brs_eq8_lam0)
    # All O(log eps), O(1), and O(eps log eps) terms must match BRS Eq. (8) identically;
    # only non-log O(eps) and O(eps^2 log eps, eps^2, eps^3) terms are omitted in BRS Eq. (8).
    if (
        sp.simplify(brs_diff.coeff(dk_s, 2) - (-sp.Rational(3, 2) * eps_s_sym - eps_s_sym**2 / 8)) != 0
        or sp.simplify(brs_diff.coeff(dk_s, 1) - (-8 * eps_s_sym + 8 * eps_s_sym**2 - 4 * eps_s_sym**2 * sp.log(eps_s_sym))) != 0
        or sp.simplify(brs_diff.subs(dk_s, 0) - (-18 * eps_s_sym + 16 * eps_s_sym**2 + 2 * eps_s_sym**3 - 12 * eps_s_sym**2 * sp.log(eps_s_sym))) != 0
    ):
        raise ValueError(f"BRS Eq.(8) large-cutoff mismatch: {brs_diff}")

    # Finite m_e check for repaired KL Eq. (9.11) (with r_Z -> r_W)
    b04 = mp.mpf("0.04")
    def kl911_sum(r: mp.mpf) -> mp.mpf:
        r1, r2 = b04 * r, r
        p = kl_p(r2, mp.mpf(0))
        l0 = kl_l(r2, mp.mpf(0))
        w1p = r1 * (1 + r1 + r2 * (3 - r1))
        w2p = -4 * r2 * r1
        w1m = -2 * r2 * (13 + 3 * r2 + r1 * (5 - r2))
        w2m = 8 * r2 * (1 + r1 + 3 * r2)
        return ((w1p + w1m) * p + (w2p + w2m) * l0) / (1 - r1)**3
    I_genw_rep = mp.quad(lambda r: kl911_sum(r) / r, [0, mp.mpf("0.5"), 1])
    if abs(I_genw_rep) > mp.mpf("1e-45"):
        raise ValueError(f"genW repaired 80-dps integral nonzero: {I_genw_rep}")

    # 2f. High-energy asymptotic sigma(gamma nu_L -> W+ e-) = 2 sqrt(2) alpha G_F = 2 pi alpha^2 / (s_W^2 M_W^2)
    # (Using G_F / sqrt(2) = g^2 / (8 M_W^2) = pi alpha / (2 s_W^2 M_W^2); violates polarized-target SR!)
    sig_gn_asym_pb = 2 * mp.sqrt(2) * ALPHA * G_F * GEV2_TO_PB
    sig_gn_asym_ew_pb = 2 * mp.pi * ALPHA**2 / (SIN2_TW * M_W**2) * GEV2_TO_PB
    # Tree-level alpha(0) vs G_F scheme differs by Delta r ~ 1 - alpha(0)/alpha(M_Z) ~ 0.069
    if abs(sig_gn_asym_pb - sig_gn_asym_ew_pb) / sig_gn_asym_pb > mp.mpf("0.08"):
        raise ValueError(f"gnWe asymptotic tree vs G_F mismatch: {sig_gn_asym_pb} vs {sig_gn_asym_ew_pb}")
    _float_check_close("thm2_gnwe_asym_sigma_pb", float(sig_gn_asym_pb), float(certs["thm2_gnwe_asym_sigma_pb"]), 1e-10)

    # 2g. Appendix B chiral coupling check
    sw2 = sp.Symbol("sw2", positive=True)
    gLu = sp.Rational(1, 2) - sp.Rational(2, 3) * sw2
    gRu = -sp.Rational(2, 3) * sw2
    gLd = -sp.Rational(1, 2) + sp.Rational(1, 3) * sw2
    gRd = sp.Rational(1, 3) * sw2
    c1u = sp.Rational(2, 3) * sp.sqrt(sw2) / sp.sqrt(1 - sw2)
    c1d = sp.Rational(1, 3) * sp.sqrt(sw2) / sp.sqrt(1 - sw2)
    c2u = (3 - 4 * sw2) / (6 * sp.sqrt(sw2 * (1 - sw2)))
    c2d = (3 - 2 * sw2) / (6 * sp.sqrt(sw2 * (1 - sw2)))
    assert sp.simplify(c1u**2 - gRu**2 / (sw2 * (1 - sw2))) == 0
    assert sp.simplify(c1d**2 - gRd**2 / (sw2 * (1 - sw2))) == 0
    assert sp.simplify(c2u**2 - gLu**2 / (sw2 * (1 - sw2))) == 0
    assert sp.simplify(c2d**2 - gLd**2 / (sw2 * (1 - sw2))) == 0

    return {
        "thm2_gnwe_ward": round(ward_gnwe, 18),
        "thm2_gnwe_massive_nu_dp": round(dp_massive_nu, 10),
        "thm2_gnwe_b1e5_err": float(f"{gnwe_b1e5_err:.3e}"),
        "thm2_gnwe_sr_sm_exact_zero": True,
        "thm2_kl96_printed_integral": round(float(kl96_printed_I), 10),
        "thm2_kl96_lnb_coeff_if_only_L_fixed": int(kl96_lnb_coeff),
        "thm2_geze_sr_sm_exact_zero": True,
        "thm2_kl98_printed_integral": round(float(kl98_printed_I), 10),
        "thm2_geze_repaired_feynman_err": float(f"{geze_rep_err:.3e}"),
        "thm2_geze_repaired_80dps_max": float(f"{max(abs(I_geze_rep_p), abs(I_geze_rep_m)):.3e}"),
        "thm2_genw_dk_feynman_err": float(f"{genw_dk_err:.3e}"),
        "thm2_genw_sr_sm_and_Odk1_zero": True,
        "thm2_genw_dk2_log_coeff": "3/4",
        "thm2_genw_dk2_const": "13/8",
        "thm2_brs95_norm_factor": brs_norm,
        "thm2_brs95_eq3_eq8_match_ok": True,
        "thm2_genw_repaired_80dps": float(f"{abs(I_genw_rep):.3e}"),
        "thm2_gnwe_asym_sigma_pb": round(float(sig_gn_asym_pb), 6),
        "thm2_appb_couplings_exact_ok": True,
    }


# ---------------------------------------------------------------------------
# Theorem 3: HBchiPT F_4^{NLO}, dispersion relation, NPDGamma, saturation
# ---------------------------------------------------------------------------
def verify_theorem3(certs: dict[str, Any]) -> dict[str, Any]:
    # 3a. Exact Taylor series of h(x) = x - arcsin(x)^2 / x
    xs = sp.Symbol("x")
    ser = sp.series(xs - sp.asin(xs) ** 2 / xs, xs, 0, 8).removeO()
    assert sp.simplify(ser - (-xs**3 / 3 - sp.Rational(8, 45) * xs**5 - sp.Rational(4, 35) * xs**7)) == 0

    # 3b. Exact branch cut arcsin(x + i0+) = pi/2 + i acosh(x) for x > 1
    z_test = mp.mpf("2.5") + mp.mpc(0, "1e-40")
    h_test = z_test - mp.asin(z_test) ** 2 / z_test
    h_re_ex = mp.mpf("2.5") - (mp.pi**2 / 4 - mp.acosh(mp.mpf("2.5")) ** 2) / mp.mpf("2.5")
    h_im_ex = -mp.pi * mp.acosh(mp.mpf("2.5")) / mp.mpf("2.5")
    branch_err = abs(h_test - mp.mpc(h_re_ex, h_im_ex))
    if branch_err > mp.mpf("1e-35"):
        raise ValueError(f"arcsin branch cut error: {branch_err}")

    # 3c. Exact HBchiPT NLO sum-rule identity: (2/pi) int_1^inf (pi acosh(x)/x)/x^2 dx = 2 * 1/2 = 1
    I_h_norm = 2 * mp.quad(lambda t: t * mp.sinh(t) / mp.cosh(t) ** 3, [0, mp.inf])
    h_norm_err = abs(I_h_norm - 1)
    if h_norm_err > mp.mpf("1e-50"):
        raise ValueError(f"HBchiPT norm identity failed: err={h_norm_err}")

    # 3d. Dispersion check below (x0=0.5) and above (x0=2.5) threshold
    def h_im(xp: mp.mpf) -> mp.mpf:
        return -mp.pi * mp.acosh(xp) / xp

    x0 = mp.mpf("0.5")
    exact_05 = x0 - mp.asin(x0) ** 2 / x0
    disp_05 = x0 + (2 * x0 / mp.pi) * mp.quad(lambda xp: h_im(xp) / (xp**2 - x0**2), [1, 2, 10, mp.inf])
    disp_sub_05 = (2 * x0**3 / mp.pi) * mp.quad(lambda xp: h_im(xp) / (xp**2 * (xp**2 - x0**2)), [1, 2, 10, mp.inf])
    disp_err_05 = max(abs(exact_05 - disp_05), abs(exact_05 - disp_sub_05))

    x1 = mp.mpf("2.5")
    exact_25 = h_re_ex
    c_pv = mp.acosh(x1) / x1
    pv_val = (
        mp.quad(lambda xp: (mp.acosh(xp) / xp - c_pv) / (xp**2 - x1**2), [1, x1, 2 * x1, mp.inf])
        + c_pv * mp.log((x1 + 1) / (x1 - 1)) / (2 * x1)
    )
    disp_25 = x1 - 2 * x1 * pv_val
    disp_err_25 = abs(exact_25 - disp_25)
    if max(disp_err_05, disp_err_25) > mp.mpf("1e-40"):
        raise ValueError(f"HBchiPT dispersion check failed: {disp_err_05}, {disp_err_25}")

    # 3e. Exact HBchiPT NLO sum-rule residual (Arb certified) & GDH benchmarks
    def _a(v: mp.mpf) -> flint.arb:
        return flint.arb(mp.nstr(v, 75))

    e2_a = flint.arb(4) * flint.arb.pi() * _a(ALPHA)
    gA_a = _a(G_A)
    mun_a = _a(MU_N)
    mup_a = _a(MU_P)
    Mp_a = _a(M_P)
    Mn_a = _a(M_N)
    Md_a = _a(M_D)
    MN_a = _a(M_AVG)
    Fpi_a = _a(F_PI)
    mpi_a = _a(M_PI)
    pb_a = _a(GEV2_TO_PB)
    ub_a = _a(GEV2_TO_UB)
    h1_npdg_a = _a(H1_NPDG)
    h1_ddh_a = _a(H1_DDH_BEST)

    def nlo_residual_pb(h1_a: flint.arb) -> flint.arb:
        c_nlo = -e2_a * gA_a * h1_a * mun_a / (flint.arb(8) * flint.arb(2).sqrt() * flint.arb.pi() ** 2 * Mp_a * Fpi_a)
        return flint.arb(2) * flint.arb.pi() * c_nlo * pb_a

    I_nlo_npdg = nlo_residual_pb(h1_npdg_a)
    I_nlo_ddh = nlo_residual_pb(h1_ddh_a)
    _arb_check_close("thm3_I_nlo_npdg_pb", I_nlo_npdg, certs["thm3_I_nlo_npdg_pb"], "1e-10")
    _arb_check_close("thm3_I_nlo_ddh_pb", I_nlo_ddh, certs["thm3_I_nlo_ddh_pb"], "1e-10")

    # PC GDH benchmarks (spin-1/2: 2 pi^2 alpha kappa^2 / M^2; spin-1 deuteron: 4 pi^2 alpha S kappa_d^2 / M_d^2)
    gdh_p = flint.arb(2) * flint.arb.pi() ** 2 * _a(ALPHA) * ((mup_a - 1) ** 2) / (Mp_a**2) * ub_a
    gdh_n = flint.arb(2) * flint.arb.pi() ** 2 * _a(ALPHA) * (mun_a**2) / (Mn_a**2) * ub_a
    kappa_d = (_a(MU_D_NM) * (Md_a / Mp_a) - flint.arb(2)) / flint.arb(2)
    gdh_d = flint.arb(4) * flint.arb.pi() ** 2 * _a(ALPHA) * (kappa_d**2) / (Md_a**2) * ub_a
    gdh_nlo_sub = _a(ALPHA) * (gA_a**2) / (flint.arb(2) * (Fpi_a**2)) * ub_a
    _arb_check_close("thm3_gdh_p_ub", gdh_p, certs["thm3_gdh_p_ub"], "1e-10")
    _arb_check_close("thm3_gdh_n_ub", gdh_n, certs["thm3_gdh_n_ub"], "1e-10")
    _arb_check_close("thm3_gdh_d_ub", gdh_d, certs["thm3_gdh_d_ub"], "1e-10")
    _arb_check_close("thm3_a3_nlo_sub_ub", gdh_nlo_sub, certs["thm3_a3_nlo_sub_ub"], "1e-10")

    # 3f. Updated low-energy constants (NPDGamma 2018)
    beta_chi = (Mp_a / Fpi_a) * gA_a * h1_npdg_a / (flint.arb(12) * flint.arb(2).sqrt() * flint.arb.pi() ** 2)
    gamma_chi = mun_a * (mpi_a / Fpi_a) * gA_a * h1_npdg_a / (flint.arb(12) * flint.arb(2).sqrt() * flint.arb.pi() ** 2)
    a_pi_coeff = flint.arb(2).sqrt() * Fpi_a * (mup_a - mun_a) / (gA_a * MN_a)
    a_pi_npdg = a_pi_coeff * h1_npdg_a
    _arb_check_close("thm3_api_coeff", a_pi_coeff, certs["thm3_api_coeff"], "1e-10")
    _arb_check_close("thm3_beta_chi_npdg", beta_chi, certs["thm3_beta_chi_npdg"], "1e-10")
    _arb_check_close("thm3_gamma_chi_npdg", gamma_chi, certs["thm3_gamma_chi_npdg"], "1e-10")

    # Verify CCK Eq. (462) A_gg(70 MeV, pi/2) = -8.77e-9 (with h1=5e-7, Fpi=93 MeV, gA=1.26)
    cck_num = mp.mpf("1.26") * mp.mpf("5e-7") * (
        (2 * mp.mpf("-1.91") + (mp.mpf("2.79") + 1) ** 2)
        - 2 * (2 * mp.mpf("-1.91") - (mp.mpf("2.79") - 1) ** 2)
    ) * (mp.mpf("0.070") ** 3)
    cck_den = 24 * mp.sqrt(2) * mp.pi**2 * mp.mpf("0.093") * (mp.mpf("0.13957039") ** 2)
    a_gg_70 = -cck_num / cck_den
    _float_check_close("thm3_cck_agg_70", float(a_gg_70), float(certs["thm3_cck_agg_70"]), 1e-6)

    # 3g. Illustrative toy two-component sensitivity model for d_Delta^+ (NOT a physical bound!)
    # Baseline shape keeps A_{pi+}(w) = A_{pi+}^{th} constant up to w_sat = 0.60 GeV, which differs
    # from Kurek & Lukaszuk (hep-ph/0402297v1, Sec. VII) where strong-interaction-corrected models
    # 4-5 are positive at threshold and negative near 0.5 GeV. We therefore vary BOTH the pi+
    # asymmetry shape (including sign-changing linear profiles crossing zero at 0.35, 0.30, 0.25 GeV)
    # and the Delta(1232) Breit-Wigner peak cross section (300, 400, 500 ub).
    # sigma_{pi+}(w) = 150 ub * sqrt(1 - w_th^2 / w^2) * (w_th / w) (~96 ub at 0.18 GeV)
    # A_D = -2 d_Delta^+ M_N / (C_3^V Lambda_chi) with C_3^V = 1.6, Lambda_chi = 1 GeV
    w_th = float(M_PI + M_PI**2 / (2 * M_P))
    w_sat = 0.60
    M_Delta = 1.232
    w_D = (M_Delta**2 - float(M_P) ** 2) / (2 * float(M_P))
    gam_D = 0.120 * M_Delta / float(M_P)  # lab-frame FWHM ~ 0.158 GeV
    ws_grid = np.linspace(w_th, w_sat, 2000)
    sig_pi = 1.50e8 * np.sqrt(np.maximum(0.0, 1.0 - (w_th / ws_grid) ** 2)) * (w_th / ws_grid)  # pb
    c_D = -2.0 * float(M_AVG) / 1.6
    a_pi_c = float(a_pi_coeff)
    h1_npdg_f = float(H1_NPDG)

    def solve_toy_case(shape_fn, sig_peak_ub: float) -> tuple[float, float, float, float]:
        sig_D = (sig_peak_ub * 1.0e6) * (0.25 * gam_D**2) / ((ws_grid - w_D) ** 2 + 0.25 * gam_D**2)
        ds_pi = 2.0 * shape_fn(ws_grid) * h1_npdg_f * sig_pi
        I_pi = float(np.trapezoid(ds_pi / ws_grid, ws_grid))
        i_D_unit = float(np.trapezoid(2.0 * c_D * sig_D / ws_grid, ws_grid))
        d_ctr = -I_pi / i_D_unit

        def sat_F(d_val: float) -> float:
            ds = ds_pi + 2.0 * c_D * d_val * sig_D
            i0 = abs(float(np.trapezoid(ds / ws_grid, ws_grid)))
            i1 = float(np.trapezoid(np.abs(ds) / ws_grid, ws_grid))
            return i0 / i1 if i1 > 0 else 1.0

        if sat_F(d_ctr) > 1e-10:
            raise ValueError("Toy model center failed to zero I_0")
        step = max(abs(d_ctr) * 0.5, 1.0e-8)
        lo_b = d_ctr
        while sat_F(lo_b) <= 0.1:
            lo_b -= step
        hi_b = d_ctr
        while sat_F(hi_b) <= 0.1:
            hi_b += step
        a_lo, b_lo = lo_b, d_ctr
        for _ in range(70):
            mid = 0.5 * (a_lo + b_lo)
            if sat_F(mid) > 0.1:
                a_lo = mid
            else:
                b_lo = mid
        a_hi, b_hi = d_ctr, hi_b
        for _ in range(70):
            mid = 0.5 * (a_hi + b_hi)
            if sat_F(mid) <= 0.1:
                a_hi = mid
            else:
                b_hi = mid
        return I_pi, d_ctr, b_lo, a_hi

    toy_shapes = [
        ("const", lambda w: a_pi_c * np.ones_like(w)),
        ("lin035", lambda w: a_pi_c * (1.0 - (w - w_th) / (0.35 - w_th))),
        ("lin030", lambda w: a_pi_c * (1.0 - (w - w_th) / (0.30 - w_th))),
        ("lin025", lambda w: a_pi_c * (1.0 - (w - w_th) / (0.25 - w_th))),
    ]
    toy_res: dict[tuple[str, int], tuple[float, float, float, float]] = {}
    for sname, sfn in toy_shapes:
        for spk in (500, 400, 300):
            toy_res[(sname, spk)] = solve_toy_case(sfn, float(spk))

    # Sanity checks: 500 -> 300 ub scales d_ctr by 5/3; sign-changing shapes shift d_ctr outside const-500 band
    I_pi_const, d_c500, d_c500_lo, d_c500_hi = toy_res[("const", 500)]
    _, d_c300, d_c300_lo, d_c300_hi = toy_res[("const", 300)]
    _float_check_close("thm3_toy_sig300_ratio", d_c300 / d_c500, 5.0 / 3.0, 1e-10)
    _float_check_close("thm3_toy_const_sig300_d_ctr", d_c300, float(certs["thm3_toy_const_sig300_d_ctr"]), 1e-6)
    _float_check_close("thm3_toy_lin030_sig300_d_ctr", toy_res[("lin030", 300)][1], float(certs["thm3_toy_lin030_sig300_d_ctr"]), 1e-6)
    # Verify non-saturation for single-sign constant threshold model when d_Delta^+ = 0
    ds_pi_only = 2.0 * a_pi_c * h1_npdg_f * sig_pi
    if abs(abs(float(np.trapezoid(ds_pi_only / ws_grid, ws_grid))) / float(np.trapezoid(np.abs(ds_pi_only) / ws_grid, ws_grid)) - 1.0) > 1e-12:
        raise ValueError("Single-sign threshold model must have F=1.0")
    all_ctrs = [v[1] for v in toy_res.values()]
    for key_sc in (("lin035", 500), ("lin030", 500), ("lin025", 500), ("const", 300)):
        if d_c500_lo <= toy_res[key_sc][1] <= d_c500_hi:
            raise ValueError(f"Toy sensitivity case {key_sc} unexpectedly stayed inside const-500 band")

    return {
        "thm3_taylor_exact_ok": True,
        "thm3_branch_err": float(f"{branch_err:.3e}"),
        "thm3_h_norm_err": float(f"{h_norm_err:.3e}"),
        "thm3_disp_err_05": float(f"{disp_err_05:.3e}"),
        "thm3_disp_err_25": float(f"{disp_err_25:.3e}"),
        "thm3_I_nlo_npdg_pb": round(float(I_nlo_npdg), 6),
        "thm3_I_nlo_ddh_pb": round(float(I_nlo_ddh), 6),
        "thm3_gdh_p_ub": round(float(gdh_p), 6),
        "thm3_gdh_n_ub": round(float(gdh_n), 6),
        "thm3_gdh_d_ub": round(float(gdh_d), 6),
        "thm3_a3_nlo_sub_ub": round(float(gdh_nlo_sub), 6),
        "thm3_api_coeff": round(float(a_pi_coeff), 6),
        "thm3_api_npdg": float(f"{float(a_pi_npdg):.6e}"),
        "thm3_beta_chi_npdg": float(f"{float(beta_chi):.6e}"),
        "thm3_gamma_chi_npdg": float(f"{float(gamma_chi):.6e}"),
        "thm3_cck_agg_70": float(f"{float(a_gg_70):.6e}"),
        "thm3_toy_const_sig500_I_pi_pb": round(I_pi_const, 4),
        "thm3_toy_const_sig500_d_ctr": float(f"{d_c500:.6e}"),
        "thm3_toy_const_sig500_band_F01": [float(f"{d_c500_lo:.6e}"), float(f"{d_c500_hi:.6e}")],
        "thm3_toy_const_sig300_d_ctr": float(f"{d_c300:.6e}"),
        "thm3_toy_const_sig300_band_F01": [float(f"{d_c300_lo:.6e}"), float(f"{d_c300_hi:.6e}")],
        "thm3_toy_lin035_sig500_d_ctr": float(f"{toy_res[('lin035', 500)][1]:.6e}"),
        "thm3_toy_lin035_sig300_d_ctr": float(f"{toy_res[('lin035', 300)][1]:.6e}"),
        "thm3_toy_lin030_sig500_d_ctr": float(f"{toy_res[('lin030', 500)][1]:.6e}"),
        "thm3_toy_lin030_sig300_d_ctr": float(f"{toy_res[('lin030', 300)][1]:.6e}"),
        "thm3_toy_lin025_sig500_d_ctr": float(f"{toy_res[('lin025', 500)][1]:.6e}"),
        "thm3_toy_lin025_sig300_d_ctr": float(f"{toy_res[('lin025', 300)][1]:.6e}"),
        "thm3_toy_d_ctr_span": [float(f"{min(all_ctrs):.6e}"), float(f"{max(all_ctrs):.6e}")],
    }


# ---------------------------------------------------------------------------
# Theorem 4: Verbatim primary-source errata audit checks
# ---------------------------------------------------------------------------
def verify_theorem4(certs: dict[str, Any]) -> dict[str, Any]:
    # 4a. arXiv:2106.06584 Eq. (2179): sqrt(4 M_p gamma_p omega) <= 108 GeV vs actual 102.51 GeV
    gp = mp.mpf("7000")
    w_gf = mp.mpf("0.4")
    sqrts_approx = mp.sqrt(4 * M_P * gp * w_gf)
    bp = mp.sqrt(1 - 1 / gp**2)
    sqrts_exact = mp.sqrt(M_P**2 + 2 * M_P * gp * w_gf * (1 + bp))
    _float_check_close("thm4_gf_sqrts_exact_gev", float(sqrts_exact), float(certs["thm4_gf_sqrts_exact_gev"]), 1e-8)

    # 4b. arXiv:2106.06584 line 1801 FOM = Rate * A^2
    rate_c12 = mp.mpf("1e14") * mp.mpf("3.6e-27") * mp.mpf("1e23")
    fom_c12 = rate_c12 * (mp.mpf("1.4e-7") ** 2)
    _float_check_close("thm4_gf_fom_c12", float(fom_c12), float(certs["thm4_gf_fom_c12"]), 1e-8)

    # 4c. hep-ph/0402297 Eq. (4.5) / line 471: g_rho = 0.43 * 4 pi vs g_rho^2 / (4 pi) = 0.43
    mu_ratio_printed_g = M_P / (mp.mpf("0.43") * 4 * mp.pi * M_RHO)
    mu_ratio_fixed_g = M_P / (mp.sqrt(mp.mpf("0.43") * 4 * mp.pi) * M_RHO)
    _float_check_close("thm4_kl_eq45_printed_g_ratio", float(mu_ratio_printed_g), float(certs["thm4_kl_eq45_printed_g_ratio"]), 1e-8)
    _float_check_close("thm4_kl_eq45_fixed_g_ratio", float(mu_ratio_fixed_g), float(certs["thm4_kl_eq45_fixed_g_ratio"]), 1e-8)

    # 4d. arXiv:1812.03352 appregge.tex Eq. (43)/(47): GLS / F3^(0) = 3 / (1/12) = 36
    # Note line 42 writes F3^(0) = (1/24) u_V^p (gives 2/24 = 1/12) vs isoscalar (1/36)(u_V + d_V) (3/36 = 1/12)
    f3_ratio = mp.mpf("3") / (mp.mpf("1") / mp.mpf("12"))
    if f3_ratio != 36:
        raise ValueError("GLS/F3^(0) ratio != 36")

    return {
        "thm4_gf_sqrts_approx_gev": round(float(sqrts_approx), 6),
        "thm4_gf_sqrts_exact_gev": round(float(sqrts_exact), 6),
        "thm4_gf_sqrts_printed_gev": 108.0,
        "thm4_gf_fom_c12": round(float(fom_c12), 8),
        "thm4_kl_eq45_printed_g_ratio": round(float(mu_ratio_printed_g), 6),
        "thm4_kl_eq45_fixed_g_ratio": round(float(mu_ratio_fixed_g), 6),
        "thm4_seng_gls_ratio": int(f3_ratio),
    }


# ---------------------------------------------------------------------------
# Section 5: Gamma Factory feasibility, pair dilution, MC pseudo-experiment
# ---------------------------------------------------------------------------
def verify_section5(certs: dict[str, Any]) -> dict[str, Any]:
    # 5a. Donnachie-Landshoff gamma-p total cross section (mb -> ub):
    # sigma_tot(s) = X * s^0.0808 + Y * s^-0.4525 with X = 67.7 ub, Y = 129 ub (PDG 2024 fit)
    def sigma_gp_ub(sqrts_gev: float) -> float:
        s = sqrts_gev * sqrts_gev
        return 67.7 * (s ** 0.0808) + 129.0 * (s ** (-0.4525))

    sqrts_max = float(mp.sqrt(M_P**2 + 2 * M_P * 7000 * 0.4 * (1 + mp.sqrt(1 - 1 / mp.mpf("7000") ** 2))))
    w_eq_max = (sqrts_max**2 - float(M_P) ** 2) / (2 * float(M_P))
    sig_tot_102 = sigma_gp_ub(sqrts_max)

    # 5b. Collider luminosity: GF (arXiv:2106.06584 line 2256): N_gam = 1e15/s, N_p = 3e10, sigma_xy = 16 um
    n_gam_coll = 1.0e15
    n_p_bunch = 3.0e10
    sig_xy_cm = 16.0e-4
    # Box overlap (as estimated in line 2264) vs Gaussian overlap 4 pi sigma_xy^2
    lumi_box = n_gam_coll * n_p_bunch / (sig_xy_cm**2)
    lumi_gauss = n_gam_coll * n_p_bunch / (4.0 * math.pi * sig_xy_cm**2)
    t_year = 1.0e7  # Snowmass year [s]
    p_gam = 1.0
    n_had_year_box = lumi_box * (sig_tot_102 * 1.0e-30) * t_year
    n_had_year_gauss = lumi_gauss * (sig_tot_102 * 1.0e-30) * t_year
    da_year_box = 1.0 / (p_gam * math.sqrt(n_had_year_box))
    da_year_gauss = 1.0 / (p_gam * math.sqrt(n_had_year_gauss))

    # Required integrated luminosity [ab^-1 = 1e42 cm^-2] for 3-sigma on A_gamma = 1e-7 and 1e-6
    def req_lumi_abinv(a_sig: float, n_sig: float, sig_ub: float) -> float:
        n_ev = (n_sig / (p_gam * a_sig)) ** 2
        return n_ev / (sig_ub * 1.0e-30) / 1.0e42

    req_ab_1e7_3sig = req_lumi_abinv(1.0e-7, 3.0, sig_tot_102)
    req_ab_1e6_3sig = req_lumi_abinv(1.0e-6, 3.0, sig_tot_102)
    years_box_1e7_3sig = req_ab_1e7_3sig * 1.0e42 / (lumi_box * t_year)

    # 5c. Fixed-target resonance mode: 100 cm LH2 (rho=0.07085 g/cm^3, X0=890 cm) with N_gam = 1e15/s
    rho_lh2 = 0.07085
    m_h_g = 1.00794 / 6.02214076e23
    n_lh2 = rho_lh2 / m_h_g  # cm^-3
    L_lh2 = 100.0            # cm
    X0_lh2 = 890.0           # cm
    att_lh2 = math.exp(-7.0 * L_lh2 / (9.0 * X0_lh2))
    sig_delta_ub = 300.0
    sig_pair_ub = 15000.0    # ~15 mb Bethe-Heitler e+e- pair production on proton at 300 MeV
    dilution_bs = sig_pair_ub / sig_delta_ub
    r_had_ft = n_gam_coll * n_lh2 * L_lh2 * att_lh2 * (sig_delta_ub * 1.0e-30)
    t_run_ft = 1.0e6         # ~11.6 days
    n_had_ft = r_had_ft * t_run_ft
    da_ft_tagged = 1.0 / (p_gam * math.sqrt(n_had_ft))
    da_ft_untagged = da_ft_tagged * math.sqrt(1.0 + dilution_bs)

    # Sanity check against certificates
    _float_check_close("sec5_coll_sqrts_gev", sqrts_max, float(certs["sec5_coll_sqrts_gev"]), 1e-8)
    _float_check_close("sec5_sig_tot_102_ub", sig_tot_102, float(certs["sec5_sig_tot_102_ub"]), 1e-8)
    _float_check_close("sec5_da_year_box", da_year_box, float(certs["sec5_da_year_box"]), 1e-8)
    _float_check_close("sec5_da_ft_tagged_1e6s", da_ft_tagged, float(certs["sec5_da_ft_tagged_1e6s"]), 1e-8)

    # 5d. Derived-error sensitivity propagation & non-circular Monte Carlo (2000 trials, seed 12292026)
    # Every bin uncertainty is derived directly from the fixed-target / GF-LHC rates above
    # (no typed-in collider errors, and NO built-in cancellation between bins).
    # We treat the 1-Snowmass-year (1e7 s) GF-LHC asymmetry precision as a representative per-bin
    # error (lower bound ignoring energy-scan luminosity splits), reporting BOTH the Donnachie-Landshoff
    # energy-integrated weights and the constant-145.018-ub reference weights.
    def sigma_gp_ub_w(w_arr: np.ndarray) -> np.ndarray:
        s_arr = float(M_P) ** 2 + 2.0 * float(M_P) * w_arr
        return 67.7 * (s_arr ** 0.0808) + 129.0 * (s_arr ** (-0.4525))

    rng = np.random.default_rng(12292026)
    n_mc = 2000
    dp_rel = 1.0e-2
    sig_hc_ft = 5.0e-9
    ln_low = math.log(0.60 / 0.15)
    ln_mid = math.log(10.0 / 0.60)
    ln_hi = math.log(5600.0 / 10.0)
    w_low_pb = 2.0 * 1.0e8 * ln_low  # representative avg sigma_had ~ 100 ub = 1e8 pb -> 2.77e8 pb
    u_mid = np.linspace(math.log(0.60), math.log(10.0), 4000)
    u_hi = np.linspace(math.log(10.0), math.log(5600.0), 4000)
    w_mid_dl_pb = float(np.trapezoid(2.0 * sigma_gp_ub_w(np.exp(u_mid)) * 1.0e6, u_mid))
    w_hi_dl_pb = float(np.trapezoid(2.0 * sigma_gp_ub_w(np.exp(u_hi)) * 1.0e6, u_hi))
    w_mid_const_pb = 2.0 * sig_tot_102 * 1.0e6 * ln_mid
    w_hi_const_pb = 2.0 * sig_tot_102 * 1.0e6 * ln_hi

    sig_I_low_stat = w_low_pb * da_ft_tagged
    sig_I_low_hc = w_low_pb * sig_hc_ft
    sig_I_mid_box = w_mid_dl_pb * da_year_box
    sig_I_hi_box = w_hi_dl_pb * da_year_box
    sig_I_mid_const_box = w_mid_const_pb * da_year_box
    sig_I_hi_const_box = w_hi_const_pb * da_year_box
    sig_I_mid_gauss = w_mid_dl_pb * da_year_gauss
    sig_I_hi_gauss = w_hi_dl_pb * da_year_gauss
    # Unmeasured w > 5600 GeV Regge rho/omega tail scale from |Delta sigma(5600)| <= 2 sigma_tot da_year
    rho_tail_5600 = (5600.0 ** (0.55 - 1.0)) / (1.0 - 0.55)
    sig_5600_ub = float(sigma_gp_ub_w(np.array([5600.0]))[0])
    sig_tail_rho_box = 2.0 * sig_5600_ub * 1.0e6 * da_year_box * rho_tail_5600
    sig_tail_rho_gauss = sig_tail_rho_box * math.sqrt(4.0 * math.pi)

    _float_check_close("sec5_mc_sig_mid_box_pb", sig_I_mid_box, float(certs["sec5_mc_sig_mid_box_pb"]), 1e-6)
    _float_check_close("sec5_mc_sig_hi_box_pb", sig_I_hi_box, float(certs["sec5_mc_sig_hi_box_pb"]), 1e-6)

    # Independent, non-cancelling synthetic input (unbalanced NLO residual; NO I_hi = -(I_low + I_mid))
    I_low_in = float(certs["thm3_I_nlo_npdg_pb"])
    I_mid_in = 0.0
    I_hi_in = 0.0
    I_sum_in = I_low_in + I_mid_in + I_hi_in

    p_meas = 1.0 + rng.normal(0.0, dp_rel, n_mc)
    I_low_obs = (I_low_in + rng.normal(0.0, sig_I_low_stat, n_mc) + rng.normal(0.0, sig_I_low_hc, n_mc)) / p_meas
    I_mid_obs = (I_mid_in + rng.normal(0.0, sig_I_mid_box, n_mc)) / p_meas
    I_hi_obs = (I_hi_in + rng.normal(0.0, sig_I_hi_box, n_mc)) / p_meas
    I_tail_obs = rng.normal(0.0, sig_tail_rho_box, n_mc)
    I_tot_obs = I_low_obs + I_mid_obs + I_hi_obs + I_tail_obs

    sig_tot_box = math.sqrt(
        sig_I_low_stat**2 + sig_I_low_hc**2 + sig_I_mid_box**2 + sig_I_hi_box**2 + sig_tail_rho_box**2 + (dp_rel * I_sum_in) ** 2
    )
    sig_tot_gauss = math.sqrt(
        sig_I_low_stat**2 + sig_I_low_hc**2 + sig_I_mid_gauss**2 + sig_I_hi_gauss**2 + sig_tail_rho_gauss**2 + (dp_rel * I_sum_in) ** 2
    )
    mc_mean = float(np.mean(I_tot_obs))
    mc_std = float(np.std(I_tot_obs, ddof=1))
    mc_mean_se = mc_std / math.sqrt(n_mc)
    mc_3sig_cov = float(np.mean(np.abs(I_tot_obs - I_sum_in) <= 3.0 * sig_tot_box))
    mc_snr_1yr_box = abs(I_sum_in) / sig_tot_box
    coll_box_err = math.sqrt(sig_I_mid_box**2 + sig_I_hi_box**2 + sig_tail_rho_box**2)
    fixed_sys_var = sig_I_low_stat**2 + sig_I_low_hc**2 + (dp_rel * I_sum_in) ** 2
    yr_per_bin_3sig_box = (3.0 * coll_box_err / math.sqrt(I_sum_in**2 - 9.0 * fixed_sys_var)) ** 2

    if abs(mc_mean - I_sum_in) > 4.0 * mc_mean_se:
        raise ValueError(f"MC mean biased beyond 4 SE: mean={mc_mean}, in={I_sum_in}, se={mc_mean_se}")
    if abs(mc_std - sig_tot_box) / sig_tot_box > 0.08:
        raise ValueError(f"MC std mismatch vs derived quadrature: mc_std={mc_std}, expected={sig_tot_box}")
    if mc_3sig_cov < 0.99 or sig_I_mid_box < 5000.0 or sig_I_hi_box < 10000.0:
        raise ValueError(f"MC derived-error sanity check failed: cov={mc_3sig_cov}, mid={sig_I_mid_box}, hi={sig_I_hi_box}")

    return {
        "sec5_coll_sqrts_gev": round(sqrts_max, 6),
        "sec5_coll_weq_gev": round(w_eq_max, 3),
        "sec5_sig_tot_102_ub": round(sig_tot_102, 6),
        "sec5_lumi_box_cm2s": float(f"{lumi_box:.6e}"),
        "sec5_lumi_gauss_cm2s": float(f"{lumi_gauss:.6e}"),
        "sec5_da_year_box": float(f"{da_year_box:.6e}"),
        "sec5_da_year_gauss": float(f"{da_year_gauss:.6e}"),
        "sec5_req_ab_1e7_3sig": round(req_ab_1e7_3sig, 4),
        "sec5_req_ab_1e6_3sig": round(req_ab_1e6_3sig, 4),
        "sec5_years_box_1e7_3sig": round(years_box_1e7_3sig, 2),
        "sec5_ft_lh2_att": round(att_lh2, 6),
        "sec5_ft_pair_dilution": round(dilution_bs, 2),
        "sec5_ft_rate_hz": float(f"{r_had_ft:.6e}"),
        "sec5_da_ft_tagged_1e6s": float(f"{da_ft_tagged:.6e}"),
        "sec5_da_ft_untagged_1e6s": float(f"{da_ft_untagged:.6e}"),
        "sec5_mc_injected_sum_pb": round(I_sum_in, 6),
        "sec5_mc_sig_low_stat_pb": round(sig_I_low_stat, 6),
        "sec5_mc_sig_low_hc_pb": round(sig_I_low_hc, 6),
        "sec5_mc_sig_mid_box_pb": round(sig_I_mid_box, 2),
        "sec5_mc_sig_hi_box_pb": round(sig_I_hi_box, 2),
        "sec5_mc_sig_mid_const145_box_pb": round(sig_I_mid_const_box, 2),
        "sec5_mc_sig_hi_const145_box_pb": round(sig_I_hi_const_box, 2),
        "sec5_mc_sig_mid_gauss_pb": round(sig_I_mid_gauss, 2),
        "sec5_mc_sig_hi_gauss_pb": round(sig_I_hi_gauss, 2),
        "sec5_mc_sig_tail_rho_box_pb": round(sig_tail_rho_box, 2),
        "sec5_mc_sig_tot_box_pb": round(sig_tot_box, 2),
        "sec5_mc_sig_tot_gauss_pb": round(sig_tot_gauss, 2),
        "sec5_mc_mean_pb": round(mc_mean, 2),
        "sec5_mc_std_pb": round(mc_std, 2),
        "sec5_mc_3sig_cov": round(mc_3sig_cov, 6),
        "sec5_mc_snr_1yr_box": float(f"{mc_snr_1yr_box:.6e}"),
        "sec5_mc_yr_per_bin_3sig_box": float(f"{yr_per_bin_3sig_box:.3e}"),
    }


def run_verification(certs: dict[str, Any], check_manifest: bool = True) -> dict[str, Any]:
    if certs.get("problem") != "PC-001229":
        raise ValueError(f"certificates problem mismatch: {certs.get('problem')}")
    summary: dict[str, Any] = {}
    summary.update(verify_theorem1(certs))
    summary.update(verify_theorem2(certs))
    summary.update(verify_theorem3(certs))
    summary.update(verify_theorem4(certs))
    summary.update(verify_section5(certs))
    if check_manifest:
        summary["manifest_files_ok"] = verify_manifest(ROOT / "manifest.json")
    return summary


def main() -> None:
    certs = json.loads((ROOT / "data" / "certificates.json").read_text(encoding="utf-8"))
    summary = run_verification(certs, check_manifest=True)
    print("PC-1229 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
