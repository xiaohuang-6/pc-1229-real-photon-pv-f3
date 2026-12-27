#!/usr/bin/env python3
"""21/21 adversarial tamper suite for PC-1229 verifier and manifest.

Each test mutates a single certificate, physical assumption, or manifest digest
and asserts BOTH failure AND an exact expected error substring.
"""
from __future__ import annotations

import copy
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify as V  # noqa: E402


def expect_err(label: str, fn, substr: str) -> None:
    try:
        fn()
    except Exception as exc:
        msg = str(exc)
        if substr not in msg:
            raise AssertionError(f"[{label}] raised wrong error: {msg!r} (expected {substr!r})")
        print(f"PASS TAMPER {label}: rejected with {msg!r}")
        return
    raise AssertionError(f"[{label}] unexpectedly PASSED!")


def main() -> None:
    certs = json.loads((ROOT / "data" / "certificates.json").read_text(encoding="utf-8"))

    # 1. Corrupt problem ID
    def t01():
        c = copy.deepcopy(certs)
        c["problem"] = "PC-999999"
        V.run_verification(c, check_manifest=False)
    expect_err("01_problem_id", t01, "certificates problem mismatch")

    # 2. Corrupt rho Regge intercept to odderon alpha=1.05 (breaks convergence)
    def t02():
        c = copy.deepcopy(certs)
        c["thm1_alpha_rho"] = "1.05"
        V.run_verification(c, check_manifest=False)
    expect_err("02_alpha_rho_superconv", t02, "thm1_alpha_rho mismatch")

    # 3. Corrupt rho tail factor at w_max=5600 GeV
    def t03():
        c = copy.deepcopy(certs)
        c["thm1_rho_tail_factor_5600"] = "0.09"
        V.run_verification(c, check_manifest=False)
    expect_err("03_rho_tail_factor", t03, "thm1_rho_tail_factor_5600 mismatch")

    # 4. Inject zero for massive neutrino Delta sigma_+ (KL Eq. 9.5 claim)
    def t04():
        c = copy.deepcopy(certs)
        c["thm2_gnwe_massive_nu_dp"] = "0.0"
        V.run_verification(c, check_manifest=False)
    expect_err("04_massive_nu_dp_zero", t04, "thm2_gnwe_massive_nu_dp mismatch")

    # 5. Corrupt KL Eq. (9.6) printed integral from -4.0 to 0.0
    def t05():
        c = copy.deepcopy(certs)
        c["thm2_kl96_printed_integral"] = "0.0"
        V.run_verification(c, check_manifest=False)
    expect_err("05_kl96_printed_I", t05, "thm2_kl96_printed_integral mismatch")

    # 6. Corrupt KL Eq. (9.8) printed kinematic integral from +2.0 to 0.0
    def t06():
        c = copy.deepcopy(certs)
        c["thm2_kl98_printed_integral"] = "0.0"
        V.run_verification(c, check_manifest=False)
    expect_err("06_kl98_printed_I", t06, "thm2_kl98_printed_integral mismatch")

    # 7. Corrupt asymptotic gamma+nu -> W+e- cross section by factor of 2
    def t07():
        c = copy.deepcopy(certs)
        c["thm2_gnwe_asym_sigma_pb"] = "12.0"
        V.run_verification(c, check_manifest=False)
    expect_err("07_gnwe_asym_sigma", t07, "thm2_gnwe_asym_sigma_pb mismatch")

    # 8. Inject DDH-old residual into NPDGamma HBchiPT NLO certificate
    def t08():
        c = copy.deepcopy(certs)
        c["thm3_I_nlo_npdg_pb"] = "28.2725"
        V.run_verification(c, check_manifest=False)
    expect_err("08_nlo_npdg_ddh_swap", t08, "thm3_I_nlo_npdg_pb mismatch")

    # 9. Flip sign of HBchiPT NLO DDH-best residual
    def t09():
        c = copy.deepcopy(certs)
        c["thm3_I_nlo_ddh_pb"] = "-26.0107"
        V.run_verification(c, check_manifest=False)
    expect_err("09_nlo_ddh_sign", t09, "thm3_I_nlo_ddh_pb mismatch")

    # 10. Swap proton GDH with neutron GDH (arXiv:2106.06584 line 1539 typo)
    def t10():
        c = copy.deepcopy(certs)
        c["thm3_gdh_p_ub"] = "232.5216"
        V.run_verification(c, check_manifest=False)
    expect_err("10_gdh_p_n_swap", t10, "thm3_gdh_p_ub mismatch")

    # 11. Corrupt deuteron GDH using wrong spin-1 g_d=1 convention
    def t11():
        c = copy.deepcopy(certs)
        c["thm3_gdh_d_ub"] = "16.256946"
        V.run_verification(c, check_manifest=False)
    expect_err("11_gdh_d_spin1_conv", t11, "thm3_gdh_d_ub mismatch")

    # 12. Corrupt A_3^{NLO} loop subtraction constant by factor of 2
    def t12():
        c = copy.deepcopy(certs)
        c["thm3_a3_nlo_sub_ub"] = "541.361"
        V.run_verification(c, check_manifest=False)
    expect_err("12_a3_nlo_factor2", t12, "thm3_a3_nlo_sub_ub mismatch")

    # 13. Corrupt Chen-Ji threshold pi+ asymmetry coeff
    def t13():
        c = copy.deepcopy(certs)
        c["thm3_api_coeff"] = "0.256758"
        V.run_verification(c, check_manifest=False)
    expect_err("13_api_coeff", t13, "thm3_api_coeff mismatch")

    # 14. Corrupt CCK Eq. (462) A_gg(70 MeV, pi/2) by dropping (1+cos theta) term
    def t14():
        c = copy.deepcopy(certs)
        c["thm3_cck_agg_70"] = "-3.76e-9"
        V.run_verification(c, check_manifest=False)
    expect_err("14_cck_agg_drop_term", t14, "thm3_cck_agg_70 mismatch")

    # 15. Inject arXiv:2106.06584 printed 108 GeV instead of exact 102.516 GeV
    def t15():
        c = copy.deepcopy(certs)
        c["thm4_gf_sqrts_exact_gev"] = "108.0"
        V.run_verification(c, check_manifest=False)
    expect_err("15_gf_sqrts_108", t15, "thm4_gf_sqrts_exact_gev mismatch")

    # 16. Inject hep-ph/0402297 Eq. (4.5) printed 0.55 into fixed g_rho ratio
    def t16():
        c = copy.deepcopy(certs)
        c["thm4_kl_eq45_printed_g_ratio"] = "0.55"
        V.run_verification(c, check_manifest=False)
    expect_err("16_kl_eq45_g_rho", t16, "thm4_kl_eq45_printed_g_ratio mismatch")

    # 17. Corrupt collider statistical precision by 10x
    def t17():
        c = copy.deepcopy(certs)
        c["sec5_da_year_box"] = "1e-6"
        V.run_verification(c, check_manifest=False)
    expect_err("17_coll_da_year", t17, "sec5_da_year_box mismatch")

    # 18. Tamper manifest.json SHA-256 digest
    def t18():
        m = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
        m["files"]["README.md"]["sha256"] = "0" * 64
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
            json.dump(m, tf)
            tmp_p = Path(tf.name)
        try:
            V.verify_manifest(tmp_p)
        finally:
            tmp_p.unlink(missing_ok=True)
    expect_err("18_manifest_sha256", t18, "manifest sha256 mismatch for README.md")

    # 19. Reject old tiny typed-in collider high-energy bin error (2.0 pb vs derived ~11,965 pb)
    def t19():
        c = copy.deepcopy(certs)
        c["sec5_mc_sig_hi_box_pb"] = "2.0"
        V.run_verification(c, check_manifest=False)
    expect_err("19_mc_tiny_hi_err", t19, "sec5_mc_sig_hi_box_pb mismatch")

    # 20. Reject 500-ub constant-shape d_Delta^+ injected into 300-ub toy sensitivity check
    def t20():
        c = copy.deepcopy(certs)
        c["thm3_toy_const_sig300_d_ctr"] = "3.078234e-8"
        V.run_verification(c, check_manifest=False)
    expect_err("20_toy_sig300_d_ctr", t20, "thm3_toy_const_sig300_d_ctr mismatch")

    # 21. Reject wrong Brodsky-Rizzo-Schmidt (hep-ph/9505441) normalization factor (4 instead of 8)
    def t21():
        c = copy.deepcopy(certs)
        c["thm2_brs95_norm_factor"] = "4"
        V.run_verification(c, check_manifest=False)
    expect_err("21_brs95_norm_factor", t21, "thm2_brs95_norm_factor mismatch")

    print("TAMPER_TESTS_REJECTED=21/21")


if __name__ == "__main__":
    main()
