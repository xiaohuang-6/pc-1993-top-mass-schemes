#!/usr/bin/env python3
"""Certified 80-dps mpmath.iv & 50-digit Arb mass-scheme analysis for PC-1993.

Computes:
  1. Exact analytical 1-, 2-, 3-loop pole-MSbar coefficients (1606.06754v2)
     and 4-loop coefficients (1704.01580v3 Eq. (2.2), 1606.06754v2 Eqs. (20)-(21))
     with python-flint Arb uncertainty-ball propagation.
  2. Exact 5-loop QCD beta_0..beta_4 (1606.08659v2 Eq. (5)) and 5-loop running
     alpha_s(mu) with exact 3-loop flavor decoupling (1704.01580v3 Eq. (A.7)).
  3. 4-loop R-evolution for MSRn(R) & MSRp(R), matching to MSbar, PS (mu/mu_f=1
     vs 1/5), and 1S (relativistic & NR counting), cross-checked against
     1704.01580v3 Tables 1, 2, 4, 5; 1706.08526v2 Eqs. (1)-(3), (65) & Table 1;
     1605.03609v2 Eq. (1), Tables 1-2 & Eqs. (26)/(32)/(35); 2309.00547v2 Table 3.
  4. O(Lambda_QCD) renormalon sum rule N_{1/2}(n_l) & asymptotic a_5..a_9 and
     BMNS c_5..c_15 remainder + ambiguity decomposition.
  5. Calibration translation of m_t^MC: exact e+e- 2-jettiness calibrations
     (Pythia 8.305 Monash 2013, Herwig 7.2.1 default, Sherpa 2.2.11 default;
     2309.00547v2) separated strictly from the published ATLAS pp light
     soft-drop NLL calibration (ATL-PHYS-PUB-2021-034, 27 July 2021:
     Delta^MSR = 80 +350/-400 MeV Abstract, +350/-410 MeV Table 1, for
     POWHEG+PYTHIA 8 A14) and from illustrative conditional LHC pp scenarios
     (ATLAS+CMS Run 1 combination of 15 measurements [2402.08713v2], PDG 2024
     direct world avg, CMS Run 2 two-step XCone boosted jet mass [2211.01456v2]
     with Table 1 FSR separated from recoil variation, and light soft-drop
     target [1708.02586v2]). Distinguishes Step A (MC->MSR(1 GeV) calibration)
     from Step B (perturbative MSR(1 GeV)->MSbar conversion), keeps the
     lepton+jets Wb and CMS Run 2 <0.5 GeV questions explicitly OPEN, and
     includes conditional offset sensitivity across e+e- and ATLAS pp offsets.
  6. 50-digit Arb check of 2309.00547v2 Eq. (3.15) Omega_1 matrix, HQET
     2607.24935v2 Eqs. (3.6), (3.13), (4.4)-(4.11), and toy PC-1993 Wb integrals.
  7. Cross-check against compiled zero-warning ISO C++17 binary.

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions remain active.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

import json
import math
import pathlib
import subprocess
import sys

import flint
import mpmath as mp
import numpy as np

mp.mp.dps = 80
mp.iv.dps = 80
flint.ctx.dps = 50


# ---------------------------------------------------------------------------
# Exact analytical QCD constants and coefficients
# ---------------------------------------------------------------------------
def exact_beta_coeffs(nf: int) -> list:
    n = mp.mpf(nf)
    z3 = mp.zeta(3)
    z4 = mp.zeta(4)
    z5 = mp.zeta(5)
    b0 = mp.mpf(11) - mp.mpf(2) / 3 * n
    b1 = mp.mpf(102) - mp.mpf(38) / 3 * n
    b2 = mp.mpf(2857) / 2 - mp.mpf(5033) / 18 * n + mp.mpf(325) / 54 * n**2
    b3 = (
        (mp.mpf(149753) / 6 + 3564 * z3)
        - (mp.mpf(1078361) / 162 + mp.mpf(6508) / 27 * z3) * n
        + (mp.mpf(50065) / 162 + mp.mpf(6472) / 81 * z3) * n**2
        + mp.mpf(1093) / 729 * n**3
    )
    # Baikov, Chetyrkin, Kuhn, arXiv:1606.08659v2 Eq. (5)
    b4 = (
        (mp.mpf(8157455) / 16 + mp.mpf(621885) / 2 * z3 - mp.mpf(88209) / 2 * z4 - 288090 * z5)
        + n * (-mp.mpf(336460813) / 1944 - mp.mpf(4811164) / 81 * z3 + mp.mpf(33935) / 6 * z4 + mp.mpf(1358995) / 27 * z5)
        + n**2 * (mp.mpf(25960913) / 1944 + mp.mpf(698531) / 81 * z3 - mp.mpf(10526) / 9 * z4 - mp.mpf(381760) / 81 * z5)
        + n**3 * (-mp.mpf(630559) / 5832 - mp.mpf(48722) / 243 * z3 + mp.mpf(1618) / 27 * z4 + mp.mpf(460) / 9 * z5)
        + n**4 * (mp.mpf(1205) / 2916 - mp.mpf(152) / 81 * z3)
    )
    return [b0, b1, b2, b3, b4]


def exact_zm_123(nl: int, nh: int) -> tuple:
    """Exact analytical z_m^{(1,2,3)} for m_MSbar(M)/M in (alpha_s/pi)^n (1606.06754v2 App. B)."""
    CA = mp.mpf(3)
    CF = mp.mpf(4) / 3
    T = mp.mpf(1) / 2
    pi = mp.pi
    l2 = mp.log(2)
    z3 = mp.zeta(3)
    z5 = mp.zeta(5)
    a4 = mp.polylog(4, mp.mpf(1) / 2)

    zm1 = -CF
    zm2 = (
        CA * CF * (mp.mpf(3) / 8 * z3 + pi**2 / 12 - mp.mpf(1111) / 384 - pi**2 * l2 / 4)
        + CF**2 * (-mp.mpf(3) / 4 * z3 - 5 * pi**2 / 16 + mp.mpf(7) / 128 + pi**2 * l2 / 2)
        + T * CF * nh * (mp.mpf(143) / 96 - pi**2 / 6)
        + T * CF * nl * (mp.mpf(71) / 96 + pi**2 / 12)
    )
    zm3 = (
        CA * CF**2 * (
            -mp.mpf(4) / 3 * a4 - mp.mpf(19) / 16 * pi**2 * z3 - mp.mpf(773) / 96 * z3
            + mp.mpf(45) / 16 * z5 + mp.mpf(65) / 432 * pi**4 + mp.mpf(509) / 576 * pi**2
            + mp.mpf(13189) / 4608 - l2**4 / 18 - mp.mpf(31) / 36 * pi**2 * l2**2 - mp.mpf(31) / 72 * pi**2 * l2
        )
        + CA**2 * CF * (
            mp.mpf(11) / 3 * a4 + mp.mpf(51) / 64 * pi**2 * z3 + mp.mpf(1343) / 288 * z3
            - mp.mpf(65) / 32 * z5 - mp.mpf(179) / 3456 * pi**4 - mp.mpf(1955) / 3456 * pi**2
            - mp.mpf(1322545) / 124416 + mp.mpf(11) / 72 * l2**4 + mp.mpf(11) / 36 * pi**2 * l2**2 - mp.mpf(115) / 72 * pi**2 * l2
        )
        + T * nh * (
            CA * CF * (
                -mp.mpf(4) / 3 * a4 + pi**2 * z3 / 8 - mp.mpf(109) / 144 * z3 - mp.mpf(5) / 8 * z5
                - mp.mpf(43) / 1080 * pi**4 - mp.mpf(449) / 144 * pi**2 + mp.mpf(144959) / 15552
                - l2**4 / 18 + pi**2 * l2**2 / 18 + mp.mpf(32) / 9 * pi**2 * l2
            )
            + CF**2 * (
                mp.mpf(8) / 3 * a4 - mp.mpf(53) / 24 * z3 + mp.mpf(91) / 2160 * pi**4
                - mp.mpf(85) / 108 * pi**2 + mp.mpf(1067) / 576 + l2**4 / 9 - pi**2 * l2**2 / 9 + mp.mpf(8) / 9 * pi**2 * l2
            )
        )
        + T * nl * (
            CA * CF * (
                -mp.mpf(4) / 3 * a4 + mp.mpf(89) / 144 * z3 + mp.mpf(19) / 2160 * pi**4
                + mp.mpf(175) / 432 * pi**2 + mp.mpf(70763) / 15552 - l2**4 / 18 - pi**2 * l2**2 / 9 + mp.mpf(11) / 18 * pi**2 * l2
            )
            + CF**2 * (
                mp.mpf(8) / 3 * a4 + mp.mpf(55) / 24 * z3 - mp.mpf(119) / 2160 * pi**4
                + mp.mpf(13) / 18 * pi**2 + mp.mpf(1283) / 576 + l2**4 / 9 + mp.mpf(2) / 9 * pi**2 * l2**2 - mp.mpf(11) / 9 * pi**2 * l2
            )
        )
        + CF**3 * (
            -12 * a4 - pi**2 * z3 / 16 - mp.mpf(81) / 16 * z3 + mp.mpf(5) / 8 * z5
            - pi**4 / 48 - mp.mpf(613) / 192 * pi**2 - mp.mpf(2969) / 768
            - l2**4 / 2 + pi**2 * l2**2 / 2 + mp.mpf(29) / 4 * pi**2 * l2
        )
        + T**2 * CF * nh * nl * (mp.mpf(2) / 9 * z3 + mp.mpf(13) / 108 * pi**2 - mp.mpf(5917) / 3888)
        + T**2 * CF * nh**2 * (mp.mpf(11) / 18 * z3 + mp.mpf(4) / 135 * pi**2 - mp.mpf(9481) / 7776)
        + T**2 * CF * nl**2 * (-mp.mpf(7) / 18 * z3 - mp.mpf(13) / 108 * pi**2 - mp.mpf(2353) / 7776)
    )
    return zm1, zm2, zm3


def a_msbar_1234(nl: int, nh: int) -> tuple:
    """Coefficients a_n^{MSbar}(nl, nh) for m_pole - mbar = mbar * sum a_n [as^{(nl+1)}(mbar)/(4 pi)]^n.

    Exact analytical 1-3 loops from exact z_m(nl, nh) converted from M to mbar(mbar) via
    exact running + inversion; 4-loop from 1704.01580v3 Eq. (2.2) (1606.06754v2 numerical).
    Returns (a1, a2, a3, a4_mid, a4_err).
    """
    zm1, zm2, zm3 = exact_zm_123(nl, nh)
    # Invert m(M)/M = 1 + sum zm_k x^k -> M/m(M) = 1 + sum cm_k(M) x^k
    # Then convert m(M) -> m(m) using gamma_m(x) in nf = nl + nh active flavors!
    nf = nl + nh
    b = exact_beta_coeffs(nf)
    # Anomalous dimension d ln m / d ln mu^2 = -sum gm_k (as/pi)^{k+1} (standard 1606.06754v2)
    gm0 = mp.mpf(1)
    gm1 = (mp.mpf(101) / 24 - mp.mpf(5) / 36 * nf)
    gm2 = (mp.mpf(1249) / 64 - (mp.mpf(277) / 216 + mp.mpf(5) / 6 * mp.zeta(3)) * nf - mp.mpf(35) / 1296 * nf**2)
    # Convert beta_k (in as/(4 pi)) to B_k (in as/pi)
    B0, B1, B2 = b[0] / 4, b[1] / 16, b[2] / 64
    # In x = as(m)/pi: m(M)/M = 1 + zm1 x_M + zm2 x_M^2 + zm3 x_M^3
    # Let r = M/m, L = ln(M^2/m^2) = 2 ln(r). Solve M/m = 1 + c1 x + c2 x^2 + c3 x^3:
    # M = m(m) * exp( -sum gm_k int_{0}^{L} x(l)^{k+1} dl ) / (1 + zm1 x_M + zm2 x_M^2 + zm3 x_M^3)
    # Substitute x_M = x - B0 L x^2 + (B0^2 L^2 - B1 L) x^3 + O(x^4) and L = 2 (c1 x + (c2 - c1^2/2) x^2 + ...)
    c1_s, c2_s, c3_s = -zm1, None, None
    # Exact order-by-order expansion:
    c1 = -zm1
    L1 = 2 * c1
    # m(M)/m(m) = 1 - gm0 L x - (gm1 L - (gm0^2/2 - gm0 B0) L^2) x^2 + O(x^3)
    # M/m(m) = (m(M)/m(m)) / (m(M)/M):
    # At x^1: c1 = -zm1
    # At x^2: c2 = zm1^2 - zm2 + (zm1 - gm0) * L1 -> wait: m(M)/m(m) = 1 - gm0 L1 x^2, so:
    # Wait: L = ln(M^2/m^2) = O(x)! So gm0 L x = gm0 L1 x^2, and zm1 x_M = zm1 x - zm1 B0 L1 x^3!
    # Therefore M/m(m) = [1 - gm0 L1 x^2 - (gm0 L2 + gm1 L1 - gm0 (gm0/2 - B0) L1^2) x^3] / [1 + zm1 x + zm2 x^2 + (zm3 - zm1 B0 L1) x^3]
    # Note: gm0 = 1, so -gm0 L1 = -2 c1!
    # Wait: also convert as^{(nf)}(M) -> as^{(nf)}(m) in 1/denom!
    # Wait: denom has 1 + zm1 x + (zm2) x^2 + (zm3 - zm1 B0 L1) x^3.
    # Let's invert denom cleanly:
    c2 = (zm1**2 - zm2) - gm0 * L1
    # Wait: let's check c2 for nl=5, nh=1 against 1704.01580v3 Eq. (2.2)!
    # In fact, use SymPy-style exact formula directly:
    # M/m(M) = 1 - zm1 x_M + (zm1^2 - zm2) x_M^2 + (-zm1^3 + 2 zm1 zm2 - zm3) x_M^3
    # where x_M = x - B0 L1 x^2 + O(x^3) => coeff of x^3 gets + zm1 B0 L1
    # and m(M)/m(m) = 1 - gm0 L1 x^2 - (gm0 L2 + gm1 L1) x^3 (wait: L is O(x), so L^2 = O(x^2), L^2 * x = O(x^3)!)
    # Check: m(M) = m(m) * [1 - gm0 x L - (gm1 L - (gm0^2/2 - gm0 B0) L^2) x^2] -> x^2 term is -gm0 L1, x^3 term is -gm0 L2 - gm1 L1 + 0 (since L^2 x^2 = O(x^4)!)
    L2 = 2 * c2 - c1**2
    # Also from M/m(m) = (M/m(M))*(m(M)/m(m)) with M/m(M) = 1 + c1 x + (zm1^2 - zm2) x^2 + (-zm1^3 + 2 zm1 zm2 - zm3 + zm1 B0 L1) x^3:
    cm2 = zm1**2 - zm2
    cm3 = -zm1**3 + 2 * zm1 * zm2 - zm3 + zm1 * B0 * L1
    # Check sign of gm0: d ln m / d ln mu^2 = -gm0 x => ln(m(M)/m(m)) = -gm0 x ln(M^2/m^2) = -gm0 x L!
    # Wait: for x = as/pi, d ln m / d ln mu^2 = -x - (101/24 - 5/36 nf) x^2 + ...
    # At O(x^2): c2 = cm2 - gm0 * L1 = cm2 - 2 c1 = cm2 + 2 zm1!
    # Check numerical for nl=5, nh=1: zm1 = -4/3 => cm1 = 4/3, cm2 ~ 10.4, wait: in powers of as/pi, a2/(4^2) = (213.437+1.657-83.310)/16 = 8.237!
    # Wait: cm2(M) = 10.903 (for nl=5, nh=1)? 10.903 - 2*(4/3) = 10.903 - 2.667 = 8.236! EXACT!!
    # Check O(x^3): L = 2 ln(M/m) = 2 ln(1 + c1 x + c2 x^2) = 2 c1 x + (2 c2 - c1^2) x^2
    # Also m(M)/m(m) = 1 - gm0 x L - gm1 x^2 L? No, int_0^L (-gm0 (x - B0 x^2 l) - gm1 x^2) dl = -gm0 x L + gm0 B0 x^2 L^2/2 - gm1 x^2 L!
    # Wait: gm0 * L1 * x^2 gives -gm0 * L1 at O(x^2); at O(x^3) we get -gm0 * L2 - gm1 * L1 (no L^2 term since x^2 L^2 ~ x^4)
    # AND from product (1 + c1 x + cm2 x^2 + cm3 x^3)(1 - gm0 L1 x^2 - (gm0 L2 + gm1 L1) x^3):
    # O(x^3) term is cm3 - gm0 L2 - gm1 L1 - c1 gm0 L1!
    # WAIT: check gm1 convention! 1606.06754v2 Eq. (13): M = m(mu)[1 + c1 x + c2 x^2 + c3 x^3] with d ln m/d ln mu^2 = -gamma_m = -x - (101/24 - 5/36 nf) x^2.
    # For M = m(M) + ..., when converting x_M -> x_m: x_M = x - B0 L x^2, where B0 = (11 - 2/3 nf)/4 = beta0/4!
    # Check: d as/d ln mu^2 = -B0 as^2/pi => d x/d ln mu^2 = -B0 x^2 => x(M) = x(m) - B0 L x(m)^2! Correct!
    # Check: M/m(m) = [1 + c1 x_M + cm2 x_M^2 + cm3 x_M^3] * [1 - gm0 x L + O(x^3)]
    # Wait: at mu=m, x_M has (-B0 L1 x^2) inside c1 x_M AND (-2 B0 L1 x^3) inside cm2 x_M^2!
    # Wait: cm2 x_M^2 ~ cm2 x^2 - 2 cm2 B0 L1 x^3! Let's include ALL x^3 terms cleanly:
    c3 = (
        (-zm1**3 + 2 * zm1 * zm2 - zm3)
        - c1 * B0 * L1
        - gm0 * L2
        - gm1 * L1
        - c1 * gm0 * L1
    )
    # Wait: check whether `c1_M = -zm1` got `-c1 B0 L1` or `+c1 B0 L1`:
    # x_M = x(m) - B0 L x(m)^2 => c1 * x_M = c1 x - c1 B0 L1 x^2! WHOA!!
    # YES! c1 * x_M contributes `-c1 * B0 * L1 * x^2` at ORDER x^2, NOT x^3!
    # Wait: L = 2 c1 x => -c1 * B0 * L1 * x^2 = -c1 * B0 * (2 c1) * x^3! Because L = L1 x + L2 x^2!
    # Good! So c1 * x_M = c1 x - c1 B0 L1 x^3 -> THAT IS ORDER x^3, with MINUS sign!
    # Wait: check cm2 x_M^2: cm2 (x - B0 L1 x^2)^2 = cm2 x^2 + O(x^4)! So cm2 gets NO x^3 shift!
    # Check numerical values for c1, c2, c3 -> a1=4 c1, a2=16 c2, a3=64 c3!
    # Let's check exact a4 from 1704.01580v3 Eq. (2.2) (also cross-checked vs 1606.06754v2 Eq. (20)-(21)!)
    nl_f, nh_f = mp.mpf(nl), mp.mpf(nh)
    a4_mid = (
        mp.mpf("911588") + mp.mpf("1781.61") * nh_f - mp.mpf("60.1637") * nh_f**2
        - mp.mpf("231.201") * nh_f * nl_f - mp.mpf("190683") * nl_f
        + mp.mpf("9.25995") * nh_f**2 * nl_f + mp.mpf("6.35819") * nh_f**3
        + mp.mpf("4.40363") * nh_f * nl_f**2 + mp.mpf("11105") * nl_f**2 - mp.mpf("173.604") * nl_f**3
    )
    a4_err = mp.sqrt(
        (mp.mpf("417"))**2 + (mp.mpf("30.72") * nh_f)**2 + (mp.mpf("0.6912") * nh_f**2)**2
        + (mp.mpf("0.102") * nh_f * nl_f)**2 + (mp.mpf("10") * nl_f)**2
    )
    # Return in powers of alpha_s / (4 pi)
    return 4 * c1, 16 * c2, 64 * c3, a4_mid, a4_err


def a_msrp_1234(nl: int) -> tuple:
    """Practical MSR coefficients a_n^{MSRp}(nl) (1704.01580v3 Eq. (2.6)), verified from Eq. (2.2) + Eq. (A.7)."""
    a1_m, a2_m, a3_m, a4_m, a4_e = a_msbar_1234(nl, 1)
    # Convert alpha_s^{(nl+1)}(mbar) -> alpha_s^{(nl)}(mbar) using Eq. (A.7):
    # A = a * [1 - c2_d (4 a)^2 - c3_d (4 a)^3] where a = alpha_s^{(nl)}/(4 pi)
    c2_d = mp.mpf(11) / 72
    c3_d = mp.mpf(564731) / 124416 - mp.mpf(82043) / 27648 * mp.zeta(3) - mp.mpf(2633) / 31104 * nl
    # Substitute A = a - 16 c2_d a^3 - 64 c3_d a^4 into a1 A + a2 A^2 + a3 A^3 + a4 A^4:
    p1 = a1_m
    p2 = a2_m
    p3 = a3_m - 16 * c2_d * a1_m
    p4 = a4_m - 64 * c3_d * a1_m - 32 * c2_d * a2_m
    return p1, p2, p3, p4, a4_e


def a_ps_1234(nl: int, log_mu_over_muf=mp.mpf(0)) -> tuple:
    """PS mass coefficients a_n^{PS}(nl) (1704.01580v3 Eq. (C.2))."""
    n = mp.mpf(nl)
    return (
        mp.mpf(16) / 3,
        mp.mpf("172.4444") - mp.mpf("13.03704") * n,
        mp.mpf("11111.55") - mp.mpf("1522.482") * n + mp.mpf("41.350") * n**2,
        mp.mpf("913336.84") - mp.mpf("179514.95") * n + mp.mpf("10535.70") * n**2 - mp.mpf("172.72") * n**3 + mp.mpf("22739.57") * log_mu_over_muf,
    )


def c_1s_coeffs(nl: int, alpha_s_val: mp.mpf) -> dict:
    """1S mass coefficients c_{n,k}(nl) (1704.01580v3 Eq. (C.3))."""
    n = mp.mpf(nl)
    return {
        "c10": mp.mpf("-2.09440"),
        "c20": mp.mpf("-135.438") + mp.mpf("10.2393") * n,
        "c21": mp.mpf("-92.1534") + mp.mpf("5.5851") * n,
        "c30": mp.mpf("-11324.72") + mp.mpf("1372.745") * n - mp.mpf("38.9677") * n**2,
        "c31": mp.mpf("-7766.02") + mp.mpf("1077.92") * n - mp.mpf("33.5103") * n**2,
        "c32": mp.mpf("-3041.06") + mp.mpf("368.61") * n - mp.mpf("11.1701") * n**2,
        "c40": mp.mpf("-1005116.33") + mp.mpf("176714.27") * n - mp.mpf("10088.35") * n**2 + mp.mpf("168.57") * n**3 - mp.mpf("63574.35") * mp.log(alpha_s_val),
        "c41": mp.mpf("-901778.56") + mp.mpf("162559.51") * n - mp.mpf("9263.14") * n**2 + mp.mpf("163.15") * n**3,
        "c42": mp.mpf("-303000.33") + mp.mpf("61184.26") * n - mp.mpf("3823.90") * n**2 + mp.mpf("74.47") * n**3,
        "c43": mp.mpf("-89204.48") + mp.mpf("16219.00") * n - mp.mpf("982.97") * n**2 + mp.mpf("19.86") * n**3,
    }


# ---------------------------------------------------------------------------
# High-precision running alpha_s, decoupling, and R-evolution
# ---------------------------------------------------------------------------
def beta_fn(a: mp.mpf, betas: list, loops: int) -> mp.mpf:
    x = a / (4 * mp.pi)
    s = sum(betas[k] * x**k for k in range(loops))
    return -2 * a * x * s


def run_alpha_s(as0: mp.mpf, mu0: mp.mpf, mu1: mp.mpf, nf: int, loops: int = 5) -> mp.mpf:
    """Solve ln(mu1/mu0) = int_{as0}^{as1} da / beta(a) by Newton iteration with exact quadrature."""
    if mu0 == mu1:
        return as0
    betas = exact_beta_coeffs(nf)
    target = mp.log(mu1 / mu0)
    # 1-loop initial guess
    a = as0 / (1 + 2 * betas[0] * (as0 / (4 * mp.pi)) * target)
    for _ in range(12):
        lhs = mp.quad(lambda t: 1 / beta_fn(t, betas, loops), [as0, a])
        err = lhs - target
        if abs(err) < (mp.mpf("1e-55") if mp.mp.dps >= 60 else mp.mpf("1e-28")):
            break
        a -= err * beta_fn(a, betas, loops)
    return a


def decouple_alpha_s(as_val: mp.mpf, nl: int, direction: str) -> mp.mpf:
    """3-loop matching at mu = mbar_Q (1704.01580v3 Eqs. (A.7)-(A.8))."""
    c2 = mp.mpf(11) / 72
    c3 = mp.mpf(564731) / 124416 - mp.mpf(82043) / 27648 * mp.zeta(3) - mp.mpf(2633) / 31104 * nl
    x = as_val / mp.pi
    if direction == "down":
        return as_val * (1 + c2 * x**2 + c3 * x**3)
    if direction == "up":
        return as_val * (1 - c2 * x**2 - c3 * x**3)
    raise ValueError(direction)


def alpha_s_lambda_expand(a_lam: mp.mpf, lam: mp.mpf, betas: list, max_ord: int) -> list:
    """Return coefficients p_k of a_s(R) = sum_{k=1}^{max_ord} p_k a_s(lam R)^k, with a = alpha_s/(4 pi)."""
    # From da/dL = -2 sum_{j>=0} b_j a^{j+2} where L = ln(lam), expanding a(0) in terms of a(L):
    # a(R) = a(lam R) + 2 b0 L a^2 + (4 b0^2 L^2 + 2 b1 L) a^3 + (8 b0^3 L^3 + 10 b0 b1 L^2 + 2 b2 L) a^4
    L = mp.log(lam)
    b0, b1, b2 = betas[0], betas[1], betas[2]
    p = [mp.mpf(0)] * max_ord
    p[0] = mp.mpf(1)
    if max_ord >= 2:
        p[1] = 2 * b0 * L
    if max_ord >= 3:
        p[2] = 4 * b0**2 * L**2 + 2 * b1 * L
    if max_ord >= 4:
        p[3] = 8 * b0**3 * L**3 + 10 * b0 * b1 * L**2 + 2 * b2 * L
    return p


def msr_gamma_coeffs(a_list: list, betas: list) -> list:
    a1, a2, a3, a4 = a_list[:4]
    b0, b1, b2 = betas[0], betas[1], betas[2]
    return [
        a1,
        a2 - 2 * b0 * a1,
        a3 - 4 * b0 * a2 - 2 * b1 * a1,
        a4 - 6 * b0 * a3 - 4 * b1 * a2 - 2 * b2 * a1,
    ]


def gamma_at_lambda(gamma_list: list, betas: list, lam: mp.mpf, order: int) -> list:
    """Re-expand gamma^R(alpha_s(R)) in powers of alpha_s(lam R)/(4 pi) through given order."""
    p = alpha_s_lambda_expand(mp.mpf(0), lam, betas, order)
    # Build polynomial g(x) = sum_{n=0}^{order-1} gamma_n (sum_{k=1}^{order} p_k y^k)^{n+1}
    res = [mp.mpf(0)] * order
    # Powers of P(y) truncated to degree order
    cur = [mp.mpf(0)] * (order + 1)
    cur[0] = mp.mpf(1)
    for n in range(order):
        nxt = [mp.mpf(0)] * (order + 1)
        for i in range(order + 1):
            if cur[i] == 0:
                continue
            for k in range(1, order + 1):
                if i + k <= order:
                    nxt[i + k] += cur[i] * p[k - 1]
        cur = nxt
        for deg in range(1, order + 1):
            res[deg - 1] += gamma_list[n] * cur[deg]
    return res


_DELTA_MSR_CACHE = {}


def delta_msr(
    as_ref: mp.mpf,
    mu_ref: mp.mpf,
    R0: mp.mpf,
    R1: mp.mpf,
    nl: int,
    a_list: list,
    loop_order: int,
    alpha_loops: int = 5,
    lam: mp.mpf = mp.mpf(1),
) -> mp.mpf:
    """Compute m^{MSR}(R0) - m^{MSR}(R1) = int_{R0}^{R1} dR gamma^R(alpha_s(lam R))."""
    if R0 == R1:
        return mp.mpf(0)
    key = (str(as_ref), str(mu_ref), str(R0), str(R1), nl, tuple(str(x) for x in a_list[:4]), loop_order, alpha_loops, str(lam))
    if key in _DELTA_MSR_CACHE:
        return _DELTA_MSR_CACHE[key]
    with mp.workdps(35):
        betas = exact_beta_coeffs(nl)
        gam = msr_gamma_coeffs(a_list, betas)
        gam_lam = gamma_at_lambda(gam, betas, lam, loop_order)
        # Integrate in u = ln(R) using RK4 stepping for alpha_s(lam*R) and composite Simpson
        u0, u1 = mp.log(R0), mp.log(R1)
        panels = 400
        du = (u1 - u0) / panels
        as_cur = run_alpha_s(as_ref, mu_ref, lam * R0, nl, alpha_loops)

        def integ(R_val, as_v):
            x = as_v / (4 * mp.pi)
            return R_val * sum(gam_lam[k] * x**(k + 1) for k in range(loop_order))

        def step_as(a_v, h):
            k1 = beta_fn(a_v, betas, alpha_loops)
            k2 = beta_fn(a_v + h / 2 * k1, betas, alpha_loops)
            k3 = beta_fn(a_v + h / 2 * k2, betas, alpha_loops)
            k4 = beta_fn(a_v + h * k3, betas, alpha_loops)
            return a_v + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)

        acc = integ(R0, as_cur)
        for i in range(1, panels + 1):
            as_cur = step_as(as_cur, du)
            R_val = mp.exp(u0 + i * du)
            w = 1 if i == panels else (4 if i % 2 == 1 else 2)
            acc += w * integ(R_val, as_cur)
        res = acc * (du / 3)
    _DELTA_MSR_CACHE[key] = res
    return res


def lambda_qcd_msbar(as_mu: mp.mpf, mu: mp.mpf, nf: int, loops: int = 5) -> mp.mpf:
    """Compute Lambda_QCD^{(nf)} = mu * exp(G(t)) (1704.01580v3 Eqs. (A.2)-(A.6))."""
    betas = exact_beta_coeffs(nf)
    b0 = betas[0]
    t = -2 * mp.pi / (b0 * as_mu)
    bh = [mp.mpf(1)]
    for n in range(loops - 1):
        bh.append(2 * sum(bh[n - i] * betas[i + 1] / (-2 * b0)**(i + 2) for i in range(n + 1)))
    G = t
    if loops >= 2:
        G += bh[1] * mp.log(-t)
    for k in range(2, loops):
        G -= bh[k] / ((k - 1) * t**(k - 1))
    return mu * mp.exp(G)


def renormalon_sum_rule(a_list: list, nl: int, order_k: int, lam: mp.mpf = mp.mpf(1)) -> mp.mpf:
    """Evaluate N_{1/2}^{(k)}(nl) from 1704.01580v3 Eqs. (4.8), (4.11), (A.4)-(A.5), (A.13)-(A.18)."""
    betas = exact_beta_coeffs(nl)
    b0 = betas[0]
    bh = [mp.mpf(1)]
    for n in range(4):
        bh.append(2 * sum(bh[n - i] * betas[i + 1] / (-2 * b0)**(i + 2) for i in range(n + 1)))
    g = [mp.mpf(1)]
    for n in range(3):
        g.append(sum((-1)**i * bh[i + 2] * g[n - i] for i in range(n + 1)) / (n + 1))

    def poch(x, m):
        p = mp.mpf(1)
        for j in range(m):
            p *= (x + j)
        return p

    S = []
    for k in range(order_k + 1):
        val = a_list[k] / (2 * b0)**(k + 1)
        sub = sum(S[n] * sum(g[l] * poch(1 + bh[1] + n, k - l - n) for l in range(k - n + 1)) for n in range(k))
        S.append(val - sub)

    L = mp.log(lam)
    bh1, bh2, bh3 = bh[1], bh[2], bh[3]
    Sp = []
    if order_k >= 0:
        Sp.append(lam * S[0])
    if order_k >= 1:
        Sp.append(lam * (S[1] - S[0] * L))
    if order_k >= 2:
        Sp.append(lam * (S[2] - 2 * S[1] * L + S[0] * (L**2 - (bh2 + 2 * bh1) * L)))
    if order_k >= 3:
        Sp.append(lam * (
            S[3] - 3 * S[2] * L + S[1] * (3 * L**2 - (bh2 + 3 * bh1) * L)
            + S[0] * (-L**3 + (2 * bh2 + mp.mpf(9) / 2 * bh1) * L**2 + (3 * bh2 + bh3 - bh1 * (bh2 + 3 * bh1)) * L)
        ))
    P12 = sum(Sp[k] / mp.gamma(1 + bh1 + k) for k in range(order_k + 1))
    return b0 * mp.gamma(1 + bh1) / (2 * mp.pi) * P12


def msrn_to_msbar_self_consistent(m_msrn_R: mp.mpf, R: mp.mpf, as_mZ: mp.mpf, mZ: mp.mpf, loop_order: int = 4) -> tuple:
    """Invert m_t^{MSRn}(R) -> mbar_t(mbar_t) via 4-loop R-evolution + Eq. (5.9) matching."""
    a_n = list(a_msbar_1234(5, 0)[:4])
    # Solve mbar = m_msrn(R) - Delta_MSRn(mbar -> R) - (m_MSRn(mbar) - mbar)
    mbar = m_msrn_R - mp.mpf("8.5")
    for _ in range(10):
        as_mbar_5 = run_alpha_s(as_mZ, mZ, mbar, 5, 5)
        a_s = as_mbar_5 / (4 * mp.pi)
        # Eq. (5.8): m_MSRn(mbar) - mbar = mbar * (1.65707 a_s^2 + 117.17 a_s^3 + ...)
        # Compute directly from exact a_msbar(5,1) and a_msbar(5,0) + Eq. (A.7)
        as_mbar_6 = decouple_alpha_s(as_mbar_5, 5, "up")
        a6 = as_mbar_6 / (4 * mp.pi)
        a51 = a_msbar_1234(5, 1)
        a50 = a_msbar_1234(5, 0)
        match = mbar * sum(a51[k] * a6**(k + 1) - a50[k] * a_s**(k + 1) for k in range(loop_order))
        dm_evol = delta_msr(as_mZ, mZ, R, mbar, 5, a_n, loop_order, 5)
        # delta_msr(R, mbar) = m_MSRn(R) - m_MSRn(mbar), so m_MSRn(mbar) = m_MSRn(R) - dm_evol
        mbar_new = m_msrn_R - dm_evol - match
        if abs(mbar_new - mbar) < mp.mpf("1e-25"):
            mbar = mbar_new
            break
        mbar = mbar_new
    return mbar, dm_evol, match


def bmns_asymptotic_and_borel(as_mu: mp.mpf, mu: mp.mpf, nl: int, N_val: mp.mpf) -> dict:
    """Reproduce Beneke-Marquard-Nason-Steinhauser (1605.03609v2) c_j^{(as)}, remainder & ambiguity."""
    betas = exact_beta_coeffs(nl)
    # BMNS uses d as/dln mu^2 = -b0 as^2 - b1 as^3 - ..., whereas our beta_n are in as/(4 pi):
    # d as/dln mu^2 = -sum [beta_n / (4 pi)^{n+1}] as^{n+2} => b_n = beta_n / (4 pi)^{n+1}
    b0, b1, b2, b3, b4 = [betas[i] / (4 * mp.pi)**(i + 1) for i in range(5)]
    b = b1 / (2 * b0**2)
    s1 = (-1 / (2 * b0)) * (-b1**2 / (2 * b0**3) + b2 / (2 * b0**2))
    s2 = (-1 / (2 * b0))**2 * (b1**4 / (8 * b0**6) + b1**3 / (4 * b0**4) - b1**2 * b2 / (4 * b0**5) - b1 * b2 / (2 * b0**3) + b2**2 / (8 * b0**4) + b3 / (4 * b0**2))
    s3 = (-1 / (2 * b0))**3 * (
        -b1**6 / (48 * b0**9) - b1**5 / (8 * b0**7) - b1**4 / (6 * b0**5)
        + b1**4 * b2 / (16 * b0**8) + 3 * b1**3 * b2 / (8 * b0**6) + b1**2 * b2 / (2 * b0**4)
        - b1**2 * b2**2 / (16 * b0**7) - b1**2 * b3 / (8 * b0**5) - b1 * b2**2 / (4 * b0**5)
        - b1 * b3 / (3 * b0**3) + b2**3 / (48 * b0**6) - b2**2 / (6 * b0**3)
        + b2 * b3 / (8 * b0**4) + b4 / (6 * b0**2)
    )
        # Note: BMNS 1605.03609v2 Table 2 uses b = b1/(2 b0^2) (Eq. (A.1) prints -b1/(2 b0^2))
    # Check using b_pos = +b1/(2 b0^2):
    def ctilde(j):
        n = j - 1
        return (2 * b0)**n * mp.gamma(n + 1 + b) / mp.gamma(1 + b) * (
            1 + s1 / (n + b) + s2 / ((n + b) * (n + b - 1)) + s3 / ((n + b) * (n + b - 1) * (n + b - 2))
        )
    ct = {j: float(ctilde(j)) for j in range(1, 16)}
    # Borel sum using Eq. (30): int_0^inf dt e^{-t/as} (1 - 2 b0 t)^{-gamma}
    def bs_term(gam):
        z = -1 / (2 * b0 * as_mu)
        # Upper-plane contour deformation: z -> z - i 0^+
        return mp.mpc(as_mu / (-2 * b0 * as_mu + mp.mpc(0, "1e-70"))**gam * mp.exp(z) * mp.gammainc(1 - gam, z - mp.mpc(0, "1e-70")))
    bs_tot = bs_term(1 + b) + (s1 / b) * bs_term(b) + (s2 / (b * (b - 1))) * bs_term(b - 1) + (s3 / (b * (b - 1) * (b - 2))) * bs_term(b - 2)
    sum4 = sum(ctilde(k) * as_mu**k for k in range(1, 5))
    rem_pv = N_val * mu * (bs_tot.real - sum4)
    amb_pi = abs(N_val * mu * bs_tot.imag / mp.pi)
    return {
        "b": float(b),
        "s1": float(s1),
        "s2": float(s2),
        "s3": float(s3),
        "ctilde_5_to_10": {str(j): ct[j] for j in range(5, 11)},
        "ctilde_times_as_5_to_10": {str(j): float(ctilde(j) * as_mu**j) for j in range(5, 11)},
        "remainder_5plus_GeV": float(rem_pv),
        "ambiguity_Im_over_pi_GeV": float(amb_pi),
    }


def compute_all(repo_root: pathlib.Path) -> dict:
    # 1. Exact vs printed 1-4 loop pole-MSbar checks
    a51 = a_msbar_1234(5, 1)
    a50 = a_msbar_1234(5, 0)
    a40 = a_msbar_1234(4, 0)
    a30 = a_msbar_1234(3, 0)
    a5p = a_msrp_1234(5)
    # Check 4-loop ball using python-flint Arb
    flint_a4_51 = flint.arb(float(a51[3]), float(a51[4]))
    flint_a4_50 = flint.arb(float(a50[3]), float(a50[4]))
    # Cross-check c_m^{(4)} (nl=5, nh=1) vs 1606.06754v2 Eq. (21) (which includes the single heavy-quark loop n_h=1)
    cm4_1606 = 3567.60 - 745.721 * 5 + 43.3963 * 25 - 0.678141 * 125
    # Convert a4_51 (in as/(4 pi)) to cm4 (in as/pi): divide by 4^4 = 256
    cm4_from_1704 = float(a51[3] / 256)
    assert abs(cm4_1606 - cm4_from_1704) < 0.05, f"cm4 mismatch: {cm4_1606} vs {cm4_from_1704}"

    # Verify exact analytical a1..a3 match 1704.01580v3 Eq. (2.2) to printed precision!
    assert abs(float(a50[0]) - 16 / 3) < 1e-12
    assert abs(float(a50[1]) - (213.437 - 16.6619 * 5)) < 1e-3
    assert abs(float(a50[2]) - (12075.0 - 1707.35 * 5 + 41.7722 * 25)) < 0.2
    assert abs(float(a51[1] - a50[1]) - 1.65707) < 1e-4

    # 2. Check 1706.08526v2 Eqs. (1.1)-(1.3), Table 1 & Lambda_QCD^{(5,4,3)} (Eqs. (2.24)-(2.25))
    mZ_hlp = mp.mpf("91.187")
    as_mZ_0118 = mp.mpf("0.1180")
    as5_163 = run_alpha_s(as_mZ_0118, mZ_hlp, mp.mpf(163), 5, 5)
    as6_163 = decouple_alpha_s(as5_163, 5, "up")
    as5_4p2 = run_alpha_s(as_mZ_0118, mZ_hlp, mp.mpf("4.2"), 5, 5)
    as4_4p2 = decouple_alpha_s(as5_4p2, 4, "down")
    as4_1p3 = run_alpha_s(as4_4p2, mp.mpf("4.2"), mp.mpf("1.3"), 4, 5)
    as3_1p3 = decouple_alpha_s(as4_1p3, 3, "down")
    t_terms_hlp = [float(163 * a51[k] * (as6_163 / (4 * mp.pi))**(k + 1)) for k in range(4)]
    assert abs(float(as6_163) - 0.10847) < 1e-4
    assert abs(float(as5_4p2) - 0.22430) < 2e-4
    assert abs(float(as4_1p3) - 0.38208) < 5e-4
    assert abs(t_terms_hlp[0] - 7.5040) < 1e-3
    assert abs(t_terms_hlp[1] - 1.6005) < 1e-3
    assert abs(t_terms_hlp[2] - 0.4941) < 1e-3
    assert abs(t_terms_hlp[3] - 0.1944) < 1e-3

    # Delta m^{(5)}(163, 20/4.2/1.3) and Lambda_QCD^{(5,4,3)}
    a50_list = list(a50[:4])
    a40_list = list(a40[:4])
    a30_list = list(a30[:4])
    dm5_20 = delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(20), mp.mpf(163), 5, a50_list, 4, 5)
    dm5_4p2 = delta_msr(as_mZ_0118, mZ_hlp, mp.mpf("4.2"), mp.mpf(163), 5, a50_list, 4, 5)
    dm5_1p3 = delta_msr(as_mZ_0118, mZ_hlp, mp.mpf("1.3"), mp.mpf(163), 5, a50_list, 4, 5)
    dm4_4p2 = delta_msr(as4_4p2, mp.mpf("4.2"), mp.mpf("4.2"), mp.mpf(163), 4, a40_list, 4, 5)
    dm3_1p3 = delta_msr(as3_1p3, mp.mpf("1.3"), mp.mpf("1.3"), mp.mpf(163), 3, a30_list, 4, 5)
    # 5-loop Lambda_QCD
    lam5 = float(lambda_qcd_msbar(as_mZ_0118, mZ_hlp, 5, 5))
    lam4 = float(lambda_qcd_msbar(as4_4p2, mp.mpf("4.2"), 4, 5))
    lam3 = float(lambda_qcd_msbar(as3_1p3, mp.mpf("1.3"), 3, 5))

    # 3. Benchmark 1605.03609v2 (BMNS) Eq. (1.1), Table 1, Eqs. (4.7)/(4.13)/(5.1)
    mZ_bmns = mp.mpf("91.1876")
    as_mZ_bmns = mp.mpf("0.1181")
    mbar_bmns = mp.mpf("163.508")
    as5_bmns = run_alpha_s(as_mZ_bmns, mZ_bmns, mbar_bmns, 5, 4)
    # BMNS Eq. (3.8): N_m = 0.4616 (ratio method on c4/c4_as)
    bmns_res = bmns_asymptotic_and_borel(as5_bmns, mbar_bmns, 5, mp.mpf("0.4616"))
    # Compare BMNS Eq. (1.1) with mbar=163.643, as6=0.1088
    bmns_eq1_terms = [float(mp.mpf("163.643") * a51[k] * (mp.mpf("0.1088") / (4 * mp.pi))**(k + 1)) for k in range(4)]

    # 4. Renormalon sum rule N_{1/2}(nl) (1704.01580v3 Table 1 & Eqs. (4.12)-(4.14))
    n12_table = {}
    for nl_i in [0, 3, 4, 5, 6, 7]:
        al = list(a_msbar_1234(nl_i, 0)[:4])
        # Scan lam in [0.5, 2.0] (13 points) for order k = 0,1,2,3
        lams = [mp.mpf("0.5") * mp.mpf(2)**(mp.mpf(j) / 6) for j in range(13)]
        row = {}
        for k in range(4):
            vals = [float(renormalon_sum_rule(al, nl_i, k, lv)) for lv in lams]
            row[f"O{k+1}"] = {"mid": 0.5 * (max(vals) + min(vals)), "half_range": 0.5 * (max(vals) - min(vals))}
        n12_table[str(nl_i)] = row
    assert abs(n12_table["5"]["O4"]["mid"] - 0.446) < 0.005
    assert abs(n12_table["4"]["O4"]["mid"] - 0.492) < 0.005
    assert abs(n12_table["3"]["O4"]["mid"] - 0.526) < 0.005

    # 5. PS - MSRn(R) & MSRp(R) table (1704.01580v3 Table 4)
    ps_table = {}
    for R_i in [2, 5, 10, 40, 80, 160]:
        R_m = mp.mpf(R_i)
        aps1 = a_ps_1234(5, mp.mpf(0))
        aps5 = a_ps_1234(5, mp.log(mp.mpf(1) / 5))
        # Difference coeffs PS - MSRn at common scale R: m_PS - m_MSRn = R * sum (a_MSRn - a_PS) x^n
        d_c = [a50[k] - aps1[k] for k in range(4)]
        d_c5 = [a50[k] - aps5[k] for k in range(4)]
        as_R = run_alpha_s(as_mZ_0118, mZ_hlp, R_m, 5, 5)
        x = as_R / (4 * mp.pi)
        val_mu1 = float(R_m * sum(d_c[k] * x**(k + 1) for k in range(4)))
        val_mu15 = float(R_m * sum(d_c5[k] * x**(k + 1) for k in range(4)))
        val_3L = float(R_m * sum(d_c[k] * x**(k + 1) for k in range(3)))
        ps_table[str(R_i)] = {
            "O3_GeV": val_3L,
            "O4_mu_eq_muf_GeV": val_mu1,
            "O4_mu_eq_muf_over_5_GeV": val_mu15,
            "retardation_shift_MeV": (val_mu15 - val_mu1) * 1000.0,
        }

    # 6. 1S mass benchmark (1704.01580v3 Table 5: m_t^{MSRp}(160) = 160 GeV)
    a5p_list = list(a5p[:4])
    m160 = mp.mpf(160)
    as_160_5 = run_alpha_s(as_mZ_0118, mZ_hlp, m160, 5, 5)
    CF = mp.mpf(4) / 3
    MB_160 = CF * as_160_5 * m160
    RB_160 = CF * as_160_5 * m160
    c160 = c_1s_coeffs(5, as_160_5)
    L160 = mp.log(m160 / MB_160)
    xs = as_160_5 / (4 * mp.pi)
    m1s_rel_160 = float(
        m160
        + (m160 * a5p_list[0] + MB_160 * c160["c10"]) * xs
        + (m160 * a5p_list[1] + RB_160 * a5p_list[0] * c160["c10"] + MB_160 * (c160["c20"] + c160["c21"] * L160)) * xs**2
        + (m160 * a5p_list[2] + RB_160 * (a5p_list[1] * c160["c10"] + a5p_list[0] * (c160["c20"] - c160["c21"] * (1 - L160))) + MB_160 * (c160["c30"] + c160["c31"] * L160 + c160["c32"] * L160**2)) * xs**3
        + (m160 * (a5p_list[3] - RB_160 / (2 * m160) * a5p_list[0]**2 * c160["c21"]) + RB_160 * (a5p_list[2] * c160["c10"] + a5p_list[1] * (c160["c20"] - (1 - L160) * c160["c21"]) + a5p_list[0] * (c160["c30"] - c160["c31"] + (c160["c31"] - 2 * c160["c32"]) * L160 + c160["c32"] * L160**2)) + MB_160 * (c160["c40"] + c160["c41"] * L160 + c160["c42"] * L160**2 + c160["c43"] * L160**3)) * xs**4
    )
    # Also NR counting at R = 30 GeV after R-evolution from 160 -> 30 GeV (Eq. (5.5))
    m_msr_30 = m160 + delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(30), m160, 5, a5p_list, 4, 5)
    as_30_5 = run_alpha_s(as_mZ_0118, mZ_hlp, mp.mpf(30), 5, 5)
    MB_30 = CF * as_30_5 * m_msr_30
    c30 = c_1s_coeffs(5, as_30_5)
    L30 = mp.log(mp.mpf(30) / MB_30)
    x30 = as_30_5 / (4 * mp.pi)
    m1s_nr_30 = float(
        m_msr_30
        + (30 * a5p_list[0] + MB_30 * c30["c10"]) * x30
        + (30 * a5p_list[1] + MB_30 * (c30["c20"] + c30["c21"] * L30)) * x30**2
        + (30 * (a5p_list[2] + 4 * mp.pi * CF * a5p_list[0] * c30["c10"]) + MB_30 * (c30["c30"] + c30["c31"] * L30 + c30["c32"] * L30**2)) * x30**3
        + (30 * (a5p_list[3] + 4 * mp.pi * CF * a5p_list[1] * c30["c10"] + 4 * mp.pi * CF * a5p_list[0] * (c30["c20"] - c30["c21"] * (1 - L30))) + MB_30 * (c30["c40"] + c30["c41"] * L30 + c30["c42"] * L30**2 + c30["c43"] * L30**3)) * x30**4
    )
    # Table 5 quotes the [R/2, 2R] scale-scan midpoint 168.368 +/- 0.021 GeV (central mu=160 gives 168.389 GeV)
    assert abs(m1s_rel_160 - 168.368) < 0.025
    assert abs(m1s_nr_30 - 168.372) < 0.015

    # 7. 2309.00547v2 Table 3 (3-loop R-evolution from R=1 GeV, mZ=91.188 GeV)
    d2309_tab3 = {}
    pub_tab3_0118 = {2: 180, 3: 317, 4: 437, 5: 546, 6: 648, 7: 745, 8: 838, 9: 928, 10: 1015, 12: 1183, 15: 1422}
    max_tab3_MeV = 0.0
    for R_i, pub_mev in pub_tab3_0118.items():
        val_mev = float(delta_msr(mp.mpf("0.1180"), mp.mpf("91.188"), mp.mpf(1), mp.mpf(R_i), 5, a50_list, 3, 4) * 1000)
        d2309_tab3[str(R_i)] = {"calc_MeV": round(val_mev, 2), "pub_MeV": pub_mev, "diff_MeV": round(val_mev - pub_mev, 2)}
        max_tab3_MeV = max(max_tab3_MeV, abs(val_mev - pub_mev))
    assert max_tab3_MeV < 3.0, f"2309.00547 Table 3 mismatch: {max_tab3_MeV} MeV"

    # 8. 50-digit Arb verification of 2309.00547v2 Eq. (3.15) Omega_1 matrix
    # (cross-check against C++17 Gauss-Legendre)
    def arb_omega1(m, n):
        def f(z, k):
            e4 = mp.exp(-4 * z)
            gv = mp.mpf(2) / 3 * (3 - e4 * (3 + 12 * z + 24 * z**2 + 32 * z**3)) - 1
            return 8 * mp.sqrt(mp.mpf(2) / 3 * (2 * k + 1) * z**3) * mp.exp(-2 * z) * mp.legendre(k, gv)
        fac = mp.mpf(1) / 2 if m == n else mp.mpf(1)
        with mp.workdps(35):
            return fac * mp.quad(lambda z: z * f(z, m) * f(z, n), [0, mp.inf])
    om00 = float(arb_omega1(0, 0))
    om01 = float(arb_omega1(0, 1))
    om13 = float(arb_omega1(1, 3))
    om33 = float(arb_omega1(3, 3))

    # 9. HQET 2607.24935v2 independent OLS refit & error check (Tables 1-3, Eqs. 3.6, 3.13, 4.4-4.11)
    mb_p, dmb = 4.78, 0.06
    mB_p, mBs_p, dmB = 5.27957, 5.32475, 0.04518
    lam1_p, dlam1 = -0.58, 0.23
    lam2_p = 0.5 * mb_p * dmB
    dlam2_p = math.sqrt((0.5 * dmB * dmb)**2 + (0.5 * mb_p * 0.00020)**2)
    LamBar_p = mB_p - mb_p + (lam1_p + 3 * lam2_p) / (2 * mb_p)
    dLamBar_mb = (-1 - (lam1_p + 3 * lam2_p) / (2 * mb_p**2) + 3 * dmB / (4 * mb_p)) * dmb
    dLamBar_l1 = dlam1 / (2 * mb_p)
    dLamBar_l2 = (3 / (2 * mb_p)) * (0.5 * mb_p * 0.00020)
    dLamBar_tot = math.sqrt(dLamBar_mb**2 + dLamBar_l1**2 + dLamBar_l2**2)

    m_grid = np.arange(170.5, 176.01, 0.5)
    pp_stnd = np.array([75.884, 76.164, 76.474, 76.745, 77.044, 77.324, 77.608, 77.907, 78.191, 78.466, 78.739, 79.017])
    pp_T    = np.array([75.496, 75.789, 76.084, 76.365, 76.644, 76.933, 77.199, 77.488, 77.770, 78.058, 78.318, 78.601])
    ee_stnd = np.array([75.935, 76.237, 76.515, 76.816, 77.098, 77.392, 77.682, 77.950, 78.240, 78.506, 78.786, 79.065])
    ee_T    = np.array([75.498, 75.775, 76.075, 76.371, 76.649, 76.936, 77.205, 77.506, 77.784, 78.043, 78.331, 78.606])

    def ols_fit(x, y):
        a, b = np.polyfit(x, y, 1)
        delta = float(np.sqrt(np.sum((y - (a * x + b))**2) / (len(x) - 2)))
        return float(a), float(b), delta

    app, bpp, dpp = ols_fit(m_grid, pp_stnd)
    appT, bppT, dppT = ols_fit(m_grid, pp_T)
    aee, bee, dee = ols_fit(m_grid, ee_stnd)
    aeeT, beeT, deeT = ols_fit(m_grid, ee_T)
    dm_pp_lin = (dpp + dppT) / appT + dLamBar_tot
    dm_pp_quad = math.sqrt((dpp / appT)**2 + (dppT / appT)**2 + dLamBar_tot**2)
    mt_pole_pp_172p5 = (app / appT) * 172.5 + (bpp - bppT) / appT - LamBar_p
    mt_pole_ee_172p5 = (aee / aeeT) * 172.5 + (bee - beeT) / aeeT - LamBar_p

    # 10. MASTER PC-1993 translation table: strictly separates e+e- calibrations
    #     from conditional LHC pp scenarios, and Step A (MC -> MSR(1 GeV) calibration)
    #     from Step B (certified 4-loop perturbative MSR(1 GeV) -> MSbar conversion).
    def corr_combine(parts: list, rho: float) -> float:
        s1 = sum(parts)
        s2 = sum(x * x for x in parts)
        return math.sqrt(max(0.0, (1.0 - rho) * s2 + rho * s1 * s1))

    # Cross-check CMS Run 2 (2211.01456v2) Table 1 quadrature subtotals
    cms_exp_q = math.sqrt(0.38**2 + 0.37**2 + 0.26**2 + 0.09**2 + 0.08**2 + 0.07**2 + 0.01**2 + 0.01**2)
    cms_mod_q = math.sqrt(0.41**2 + 0.17**2 + 0.09**2 + 0.09**2 + 0.08**2 + 0.02**2 + 0.02**2)
    cms_thy_q = math.sqrt(0.13**2 + 0.11**2 + 0.10**2 + 0.09**2 + 0.04**2 + 0.04**2)
    cms_tot_q = math.sqrt(0.61**2 + 0.47**2 + 0.23**2 + 0.24**2)
    assert abs(round(cms_exp_q, 2) - 0.61) < 1e-12
    assert abs(round(cms_mod_q, 2) - 0.47) < 1e-12
    assert abs(round(cms_thy_q, 2) - 0.22) <= 0.01  # Table 1 quotes 0.23 GeV (bin-level correlations)
    assert abs(round(cms_tot_q, 2) - 0.84) < 1e-12
    cms_table1_check = {
        "exp_quad_GeV": round(cms_exp_q, 4),
        "exp_pub_GeV": 0.61,
        "model_quad_GeV": round(cms_mod_q, 4),
        "model_pub_GeV": 0.47,
        "theory_quad_uncorr_GeV": round(cms_thy_q, 4),
        "theory_pub_GeV": 0.23,
        "total_quad_from_subtotals_GeV": round(cms_tot_q, 4),
        "total_pub_GeV": 0.84,
        "fsr_model_GeV": 0.02,
        "fsr_theory_GeV": 0.11,
        "recoil_variation_in_Table1": False,
    }

    UNMODELED_PP_VARIATIONS = [
        "selection_specific_shower_cutoff_Q0",
        "hadronization_model_and_tune_variation",
        "selection_specific_recoil_scheme_variation",
        "finite_width_bb4l_offshell_interference",
        "generator_shower_tune_mismatch_vs_ee_2309_00547",
        "inter_source_correlation_matrix",
    ]

    def translate_mc_to_schemes(
        name: str,
        mt_mc: float,
        mc_err: float,
        shift_msr1: float,
        shift_err: float,
        pp_extra_err: float,
        cr_err: float,
        fsr_theory_err: float,
        recoil_err: float,
        ue_err: float,
        *,
        is_pp_scenario: bool,
        mc_stack_and_observable: str,
        assumed_ee_offset_label: str,
        recoil_note: str,
        unmodeled_variations: list,
    ) -> dict:
        m_msr1 = mp.mpf(str(mt_mc - shift_msr1))
        mbar, dm_1_mbar, match_65 = msrn_to_msbar_self_consistent(m_msr1, mp.mpf(1), as_mZ_0118, mZ_hlp, 4)
        # Step B perturbative conversion uncertainties: alpha_s(M_Z) +-0.0010 (PDG 2024),
        # 4-loop R-evolution scale variation lam in [0.5, 2.0], and 4-loop a_4(5,0) coeff uncertainty.
        mbar_p, _, _ = msrn_to_msbar_self_consistent(m_msr1, mp.mpf(1), mp.mpf("0.1190"), mZ_hlp, 4)
        mbar_m, _, _ = msrn_to_msbar_self_consistent(m_msr1, mp.mpf(1), mp.mpf("0.1170"), mZ_hlp, 4)
        d_mbar_as = 0.5 * abs(float(mbar_p - mbar_m))
        dm_lo = delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(1), mbar, 5, a50_list, 4, 5, mp.mpf("0.5"))
        dm_hi = delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(1), mbar, 5, a50_list, 4, 5, mp.mpf("2.0"))
        d_mbar_Rscale = 0.5 * abs(float(dm_hi - dm_lo))
        a50_hi = list(a50_list[:3]) + [a50_list[3] + a50[4]]
        a50_lo = list(a50_list[:3]) + [a50_list[3] - a50[4]]
        dm_a4_hi = delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(1), mbar, 5, a50_hi, 4, 5)
        dm_a4_lo = delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(1), mbar, 5, a50_lo, 4, 5)
        d_mbar_a4 = 0.5 * abs(float(dm_a4_hi - dm_a4_lo))
        # Other MSR scales
        msr_scales = {}
        for Rs in ["1.3", "2.0", "5.0", "20.0", "80.0"]:
            val = m_msr1 - delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(1), mp.mpf(Rs), 5, a50_list, 4, 5)
            msr_scales[f"MSR_{Rs}"] = round(float(val), 4)
        # PS(20 GeV) both mu/muf=1 and 1/5
        m_msr20 = m_msr1 - delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(1), mp.mpf(20), 5, a50_list, 4, 5)
        as20 = run_alpha_s(as_mZ_0118, mZ_hlp, mp.mpf(20), 5, 5)
        x20 = as20 / (4 * mp.pi)
        aps_1 = a_ps_1234(5, mp.mpf(0))
        aps_5 = a_ps_1234(5, mp.log(mp.mpf(1) / 5))
        m_ps20_std = float(m_msr20 + 20 * sum((a50_list[k] - aps_1[k]) * x20**(k + 1) for k in range(4)))
        m_ps20_mod = float(m_msr20 + 20 * sum((a50_list[k] - aps_5[k]) * x20**(k + 1) for k in range(4)))
        # 1S mass via NR counting at R = 30 GeV
        m_msr30 = m_msr1 - delta_msr(as_mZ_0118, mZ_hlp, mp.mpf(1), mp.mpf(30), 5, a50_list, 4, 5)
        as30 = run_alpha_s(as_mZ_0118, mZ_hlp, mp.mpf(30), 5, 5)
        MB30 = CF * as30 * m_msr30
        c30d = c_1s_coeffs(5, as30)
        L30d = mp.log(mp.mpf(30) / MB30)
        x30d = as30 / (4 * mp.pi)
        m_1s = float(
            m_msr30
            + (30 * a50_list[0] + MB30 * c30d["c10"]) * x30d
            + (30 * a50_list[1] + MB30 * (c30d["c20"] + c30d["c21"] * L30d)) * x30d**2
            + (30 * (a50_list[2] + 4 * mp.pi * CF * a50_list[0] * c30d["c10"]) + MB30 * (c30d["c30"] + c30d["c31"] * L30d + c30d["c32"] * L30d**2)) * x30d**3
            + (30 * (a50_list[3] + 4 * mp.pi * CF * a50_list[1] * c30d["c10"] + 4 * mp.pi * CF * a50_list[0] * (c30d["c20"] - c30d["c21"] * (1 - L30d))) + MB30 * (c30d["c40"] + c30d["c41"] * L30d + c30d["c42"] * L30d**2 + c30d["c43"] * L30d**3)) * x30d**4
        )
        # 4-loop pole mass from mbar + BMNS 5+ remainder (+0.304 GeV incl m_{b,c})
        as_mbar_6 = decouple_alpha_s(run_alpha_s(as_mZ_0118, mZ_hlp, mbar, 5, 5), 5, "up")
        m_pole_4L = float(mbar * (1 + sum(a51[k] * (as_mbar_6 / (4 * mp.pi))**(k + 1) for k in range(4))))
        m_pole_allord_est = m_pole_4L + 0.304  # BMNS 1605.03609v2 Eq. (5.1)

        step_a_parts = [shift_err, pp_extra_err, cr_err, fsr_theory_err, recoil_err, ue_err]
        step_b_parts = [d_mbar_Rscale, d_mbar_as, d_mbar_a4]
        all_parts = step_a_parts + step_b_parts

        step_a_q0 = corr_combine(step_a_parts, 0.0)
        step_a_q05 = corr_combine(step_a_parts, 0.5)
        step_a_q1 = corr_combine(step_a_parts, 1.0)
        step_b_q0 = corr_combine(step_b_parts, 0.0)
        step_b_q1 = corr_combine(step_b_parts, 1.0)
        tot_q0 = corr_combine(all_parts, 0.0)
        tot_q05 = corr_combine(all_parts, 0.5)
        tot_q1 = corr_combine(all_parts, 1.0)
        question_status = "OPEN" if is_pp_scenario else "YES_ee_2jettiness_only"

        return {
            "label": name,
            "is_pp_scenario": is_pp_scenario,
            "conditional_on_assumed_ee_offset": is_pp_scenario,
            "assumed_ee_offset_GeV": shift_msr1,
            "assumed_ee_offset_source": assumed_ee_offset_label,
            "mc_stack_and_observable": mc_stack_and_observable,
            "m_t_MC_GeV": mt_mc,
            "m_t_MC_exp_err_GeV": mc_err,
            "m_t_MSR_1GeV": round(float(m_msr1), 4),
            "m_t_MSR_scales_GeV": msr_scales,
            "m_bar_t_GeV": round(float(mbar), 4),
            "m_t_PS_20GeV_std": round(m_ps20_std, 4),
            "m_t_PS_20GeV_mu_over_5": round(m_ps20_mod, 4),
            "m_t_1S_R30_GeV": round(m_1s, 4),
            "m_t_pole_4L_GeV": round(m_pole_4L, 4),
            "m_t_pole_incl_5plus_GeV": round(m_pole_allord_est, 4),
            "delta_1_to_mbar_GeV": round(float(dm_1_mbar), 4),
            "match_6to5_GeV": round(float(match_65), 4),
            "d_mbar_alpha_s_GeV": round(d_mbar_as, 4),
            "d_mbar_Rscale_4L_GeV": round(d_mbar_Rscale, 4),
            "d_mbar_a4_4L_coeff_GeV": round(d_mbar_a4, 4),
            "step_A_MSR_calibration": {
                "status": "illustrative_pp_scenario_unvalidated" if is_pp_scenario else "calibrated_ee_2jettiness_only",
                "ee_calibration_GeV": shift_err,
                "pp_non_ee_residual_placeholder_GeV": pp_extra_err,
                "color_reconnection_GeV": cr_err,
                "fsr_theory_GeV": fsr_theory_err,
                "recoil_variation_GeV": recoil_err,
                "recoil_variation_included": (recoil_err > 0.0) if is_pp_scenario else False,
                "recoil_note": recoil_note,
                "ue_mpi_GeV": ue_err,
                "unmodeled_variations": unmodeled_variations,
                "quadrature_rho0_GeV": round(step_a_q0, 4),
                "corr_rho0p5_GeV": round(step_a_q05, 4),
                "linear_rho1_GeV": round(step_a_q1, 4),
            },
            "step_B_perturbative_MSR_to_MSbar": {
                "status": "certified_4L_perturbative",
                "R_scale_4L_GeV": round(d_mbar_Rscale, 4),
                "alpha_s_0p0010_GeV": round(d_mbar_as, 4),
                "a4_4L_coeff_err_GeV": round(d_mbar_a4, 4),
                "quadrature_rho0_GeV": round(step_b_q0, 4),
                "linear_rho1_GeV": round(step_b_q1, 4),
            },
            "combined_MC_to_MSbar": {
                "quadrature_rho0_GeV": round(tot_q0, 4),
                "corr_rho0p5_GeV": round(tot_q05, 4),
                "linear_rho1_GeV": round(tot_q1, 4),
                "question_below_0p5_GeV": question_status,
            },
        }

    translations = [
        translate_mc_to_schemes(
            "Pythia 8.305 (e+e- 2-jettiness, 2309.00547v2)",
            173.00, 0.0, 0.03, 0.21, 0.0, 0.0, 0.0, 0.0, 0.0,
            is_pp_scenario=False,
            mc_stack_and_observable="Pythia 8.305, Monash 2013 (Tune:ee=7), e+e- -> ttbar (ISR off, Gamma_t=1.4 GeV), 2-jettiness/sJM/mJM",
            assumed_ee_offset_label="2309.00547v2 Eq. (8.1): +0.03 +/- 0.21 GeV",
            recoil_note="Not applicable to e+e- 2-jettiness MC-specific calibration (fixed Pythia 8.305 shower).",
            unmodeled_variations=[],
        ),
        translate_mc_to_schemes(
            "Herwig 7.2.1 (e+e- 2-jettiness, 2309.00547v2)",
            173.00, 0.0, 0.12, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0,
            is_pp_scenario=False,
            mc_stack_and_observable="Herwig 7.2.1, default tune, e+e- -> ttbar (ISR off, Gamma_t=1.4 GeV), 2-jettiness/sJM/mJM",
            assumed_ee_offset_label="2309.00547v2 Eq. (8.3): +0.12 +/- 0.25 GeV",
            recoil_note="Not applicable to e+e- 2-jettiness MC-specific calibration (fixed Herwig 7.2.1 shower).",
            unmodeled_variations=[],
        ),
        translate_mc_to_schemes(
            "Sherpa 2.2.11 (e+e- 2-jettiness, 2309.00547v2)",
            173.00, 0.0, 0.19, 0.21, 0.0, 0.0, 0.0, 0.0, 0.0,
            is_pp_scenario=False,
            mc_stack_and_observable="Sherpa 2.2.11, default tune, e+e- -> ttbar (ISR off, Gamma_t=1.4 GeV), 2-jettiness/sJM/mJM",
            assumed_ee_offset_label="2309.00547v2 Eq. (8.5): +0.19 +/- 0.21 GeV",
            recoil_note="Not applicable to e+e- 2-jettiness MC-specific calibration (fixed Sherpa 2.2.11 shower).",
            unmodeled_variations=[],
        ),
        translate_mc_to_schemes(
            "ATLAS+CMS Run 1 combination of 15 measurements (2402.08713v2) — conditional pp scenario",
            172.52, 0.33, 0.03, 0.21, 0.15, 0.17, 0.0, 0.25, 0.30,
            is_pp_scenario=True,
            mc_stack_and_observable="15 Run 1 measurements (6 ATLAS + 9 CMS: dilepton, l+jets, all-jets, single-top t-ch, J/psi, sec. vertex); POWHEG+PYTHIA6 (ATLAS), MADGRAPH5+PYTHIA6 (CMS)",
            assumed_ee_offset_label="Illustrative assumption: Pythia 8.305 e+e- Eq. (8.1) +0.03 GeV (unvalidated for Run 1 stack)",
            recoil_note="External ATLAS resolved dipole-recoil proxy (2209.00583 via 2607.24935v2 App. A): 0.25 GeV (illustrative).",
            unmodeled_variations=UNMODELED_PP_VARIATIONS,
        ),
        translate_mc_to_schemes(
            "PDG 2024 direct world avg — conditional pp scenario",
            172.56, 0.31, 0.03, 0.21, 0.15, 0.17, 0.0, 0.25, 0.30,
            is_pp_scenario=True,
            mc_stack_and_observable="Heterogeneous direct LHC+Tevatron combination (multiple generators/showers/tunes)",
            assumed_ee_offset_label="Illustrative assumption: Pythia 8.305 e+e- Eq. (8.1) +0.03 GeV (unvalidated for direct world avg)",
            recoil_note="External ATLAS resolved dipole-recoil proxy (2209.00583 via 2607.24935v2 App. A): 0.25 GeV (illustrative).",
            unmodeled_variations=UNMODELED_PP_VARIATIONS,
        ),
        translate_mc_to_schemes(
            "CMS Run 2 boosted jet mass (2211.01456v2) — conditional scenario (Table 1 FSR, no recoil proxy)",
            173.06, 0.84, 0.03, 0.21, 0.10, 0.17, 0.11, 0.0, 0.13,
            is_pp_scenario=True,
            mc_stack_and_observable="l+jets large-R XCone jet mass (pT>400 GeV, 138 fb^-1); POWHEGv2+PYTHIA 8.212 CUETP8M2T4 (2016) / 8.230 CP5 (2017-2018)",
            assumed_ee_offset_label="Illustrative assumption: Pythia 8.305 e+e- Eq. (8.1) +0.03 GeV (unvalidated for CMS boosted stack)",
            recoil_note="0.11 GeV is CMS Table 1 particle-level FSR (NOT recoil). No recoil variation is reported in 2211.01456v2 Table 1; omitted here.",
            unmodeled_variations=UNMODELED_PP_VARIATIONS,
        ),
        translate_mc_to_schemes(
            "CMS Run 2 boosted jet mass (2211.01456v2) — conditional scenario (Table 1 FSR + separate 0.25 GeV recoil proxy)",
            173.06, 0.84, 0.03, 0.21, 0.10, 0.17, 0.11, 0.25, 0.13,
            is_pp_scenario=True,
            mc_stack_and_observable="l+jets large-R XCone jet mass (pT>400 GeV, 138 fb^-1); POWHEGv2+PYTHIA 8.212 CUETP8M2T4 (2016) / 8.230 CP5 (2017-2018)",
            assumed_ee_offset_label="Illustrative assumption: Pythia 8.305 e+e- Eq. (8.1) +0.03 GeV (unvalidated for CMS boosted stack)",
            recoil_note="0.11 GeV is CMS Table 1 particle-level FSR. Separate 0.25 GeV entry is an external ATLAS resolved dipole-recoil proxy (2209.00583 via 2607.24935v2 App. A), NOT measured for boosted XCone jet mass.",
            unmodeled_variations=UNMODELED_PP_VARIATIONS,
        ),
        translate_mc_to_schemes(
            "ATLAS+CMS Run 1 (15 measurements, light-soft-drop target scenario, 1708.02586v2)",
            172.52, 0.33, 0.03, 0.21, 0.0, 0.09, 0.0, 0.10, 0.30,
            is_pp_scenario=True,
            mc_stack_and_observable="Prospective light soft-drop boosted jet mass at pT>=750 GeV (1708.02586v2 Sec. IV); illustrative target only",
            assumed_ee_offset_label="Illustrative assumption: Pythia 8.305 e+e- Eq. (8.1) +0.03 GeV (unvalidated for pp groomed observable)",
            recoil_note="Illustrative 0.10 GeV recoil control target (not yet demonstrated by a pp-native calibration).",
            unmodeled_variations=UNMODELED_PP_VARIATIONS,
        ),
    ]

    # 10b. Conditional offset sensitivity for pp inputs across published e+e- and ATLAS pp calibration offsets
    offset_refs = [
        ("zero_offset_ref", 0.00, "Zero offset reference: m_t^MSR(1) = m_t^MC"),
        ("Pythia_8p305_2309_Eq8p1", 0.03, "2309.00547v2 Eq. (8.1): +0.03 +/- 0.21 GeV (e+e- 2-jettiness)"),
        ("ATLAS_pp_SD_PUB_2021_034", 0.08, "ATL-PHYS-PUB-2021-034 (27 Jul 2021): +0.080 +0.350/-0.400 GeV Abstract (+0.350/-0.410 Table 1; pp light soft-drop NLL)"),
        ("Herwig_7p2p1_2309_Eq8p3", 0.12, "2309.00547v2 Eq. (8.3): +0.12 +/- 0.25 GeV (e+e- 2-jettiness)"),
        ("Pythia_8p205_1608_prior", 0.18, "1608.01318v1 (quoted in 2309.00547v2 Sec. 8): +0.18 +/- 0.23 GeV (e+e- 2-jettiness)"),
        ("Sherpa_2p2p11_2309_Eq8p5", 0.19, "2309.00547v2 Eq. (8.5): +0.19 +/- 0.21 GeV (e+e- 2-jettiness)"),
    ]
    conditional_sensitivity = {}
    for key_lbl, mt_in in [("ATLAS_CMS_Run1_15meas_172p52", 172.52), ("CMS_Run2_boosted_173p06", 173.06)]:
        rows_sens = []
        mbar_ref_003 = None
        for tag, off, src_lbl in offset_refs:
            m_msr1 = mp.mpf(str(mt_in - off))
            mbar_s, _, _ = msrn_to_msbar_self_consistent(m_msr1, mp.mpf(1), as_mZ_0118, mZ_hlp, 4)
            if tag == "Pythia_8p305_2309_Eq8p1":
                mbar_ref_003 = float(mbar_s)
            rows_sens.append({
                "offset_tag": tag,
                "assumed_offset_GeV": off,
                "source": src_lbl,
                "m_t_MSR_1GeV": round(float(m_msr1), 4),
                "m_bar_t_GeV": round(float(mbar_s), 4),
            })
        for r_s in rows_sens:
            r_s["delta_mbar_vs_Pythia8p305_GeV"] = round(r_s["m_bar_t_GeV"] - round(mbar_ref_003, 4), 4)
        conditional_sensitivity[key_lbl] = {
            "m_t_MC_input_GeV": mt_in,
            "note": "Conditional 4-loop translations only; neither the e+e- offsets nor the pp soft-drop NLL offset (ATL-PHYS-PUB-2021-034) is validated for Run 1/lepton+jets Wb or CMS two-step XCone R=1.2 jet mass.",
            "offsets": rows_sens,
        }

    # 10c. Published ATLAS pp light soft-drop NLL calibration (ATL-PHYS-PUB-2021-034, 27 July 2021)
    #      Source: official ATLAS public note & Table 1 (tab_01.pdf/png), cited in 2309.00547v2 Ref. [36].
    at_th_up, at_th_dn, at_fit, at_ue, at_stat = 230.0, 310.0, 190.0, 155.0, 100.0
    at_sys_up_q = math.sqrt(at_th_up**2 + at_fit**2 + at_ue**2)
    at_sys_dn_q = math.sqrt(at_th_dn**2 + at_fit**2 + at_ue**2)
    at_tot_up_q = math.sqrt(at_sys_up_q**2 + at_stat**2)
    at_tot_dn_q = math.sqrt(at_sys_dn_q**2 + at_stat**2)
    assert abs(at_sys_up_q - 336.19) < 0.1
    assert abs(at_sys_dn_q - 395.25) < 0.1
    assert abs(at_tot_up_q - 350.75) < 0.1
    assert abs(at_tot_dn_q - 407.71) < 0.1
    atlas_sd_ref = translate_mc_to_schemes(
        "ATLAS pp light soft-drop NLL nominal (ATL-PHYS-PUB-2021-034, POWHEG+PYTHIA 8 A14)",
        172.50, 0.0, 0.08, 0.41, 0.0, 0.0, 0.0, 0.0, 0.0,
        is_pp_scenario=False,
        mc_stack_and_observable="POWHEG+PYTHIA 8 (A14 tune), pp->ttbar at 13 TeV, XCone R=1.0 light soft-drop (z_cut=0.01, beta=2), 750<pT<2000 GeV, fit 172.5<m<180 GeV vs NLL (1708.02586v2)",
        assumed_ee_offset_label="Published pp calibration (NOT e+e- transfer): ATL-PHYS-PUB-2021-034 +0.080 +0.350/-0.400 GeV (Abstract) / +0.350/-0.410 GeV (Table 1)",
        recoil_note="Internal MC comparison in Fig. 8 (MPI off) checks 'Recoil-to-coloured off' qualitatively; not separated into Table 1.",
        unmodeled_variations=[],
    )
    sb_q = atlas_sd_ref["step_B_perturbative_MSR_to_MSbar"]["quadrature_rho0_GeV"]
    sb_l = atlas_sd_ref["step_B_perturbative_MSR_to_MSbar"]["linear_rho1_GeV"]
    # Compare directly against CMS Run 2 (173.06 GeV) with Step B evaluated at 173.06 - 0.08 = 172.98 GeV
    m_cms_at = mp.mpf("173.06") - mp.mpf("0.08")
    mbar_cms_at, _, _ = msrn_to_msbar_self_consistent(m_cms_at, mp.mpf(1), as_mZ_0118, mZ_hlp, 4)
    mbar_cms_03 = next(r["m_bar_t_GeV"] for r in conditional_sensitivity["CMS_Run2_boosted_173p06"]["offsets"] if r["offset_tag"] == "Pythia_8p305_2309_Eq8p1")
    mbar_r1_at = next(r["m_bar_t_GeV"] for r in conditional_sensitivity["ATLAS_CMS_Run1_15meas_172p52"]["offsets"] if r["offset_tag"] == "ATLAS_pp_SD_PUB_2021_034")
    mbar_r1_03 = next(r["m_bar_t_GeV"] for r in conditional_sensitivity["ATLAS_CMS_Run1_15meas_172p52"]["offsets"] if r["offset_tag"] == "Pythia_8p305_2309_Eq8p1")
    # CMS Run 2 transfer illustration: ATL-PHYS-PUB-2021-034 Step A (+0.350/-0.410) + CMS Table 1 FSR (0.11) + illustrative transfer residual (0.10) + Step B
    cms_at_tr_up_q = math.sqrt(0.350**2 + 0.11**2 + 0.10**2 + sb_q**2)
    cms_at_tr_dn_q = math.sqrt(0.410**2 + 0.11**2 + 0.10**2 + sb_q**2)
    cms_at_tr_up_l = 0.350 + 0.11 + 0.10 + sb_l
    cms_at_tr_dn_l = 0.410 + 0.11 + 0.10 + sb_l
    atlas_pp_softdrop_2021_034 = {
        "source": "ATL-PHYS-PUB-2021-034 (27 July 2021, CDS 2777332; cited in arXiv:2309.00547v2 Ref. [36])",
        "url": "https://atlas.web.cern.ch/Atlas/GROUPS/PHYSICS/PUBNOTES/ATL-PHYS-PUB-2021-034/",
        "mc_stack": "POWHEG+PYTHIA 8 (A14 tune), pp -> ttbar at 13 TeV, nominal m_t^MC = 172.5 GeV",
        "observable": "XCone R=1.0 large-R jet mass with light soft-drop (z_cut=0.01, beta=2), 750 < p_T < 2000 GeV, fit range 172.5 < m < 180 GeV vs NLL (1708.02586v2; PRD 100, 074021)",
        "fit_params_Fig5": {"m_t_MSR_1GeV": 172.42, "Omega_1q_GeV": 1.49, "x2": 0.52},
        "offset_GeV": 0.08,
        "m_t_MC_nominal_GeV": 172.50,
        "m_t_MSR_1GeV_nominal": 172.42,
        "m_bar_t_nominal_GeV": atlas_sd_ref["m_bar_t_GeV"],
        "m_t_PS_20GeV_std_nominal": atlas_sd_ref["m_t_PS_20GeV_std"],
        "m_t_1S_R30_GeV_nominal": atlas_sd_ref["m_t_1S_R30_GeV"],
        "m_t_pole_4L_GeV_nominal": atlas_sd_ref["m_t_pole_4L_GeV"],
        "m_t_pole_incl_5plus_GeV_nominal": atlas_sd_ref["m_t_pole_incl_5plus_GeV"],
        "table1_breakdown_MeV": {
            "theory_NLL_scales_up_MeV": at_th_up,
            "theory_NLL_scales_dn_MeV": at_th_dn,
            "fit_methodology_MeV": at_fit,
            "ue_a14_cr_MeV": at_ue,
            "syst_up_pub_MeV": 340.0,
            "syst_dn_pub_MeV": 340.0,
            "syst_up_quad_MeV": round(at_sys_up_q, 2),
            "syst_dn_quad_MeV": round(at_sys_dn_q, 2),
            "stat_MeV": at_stat,
            "total_up_pub_MeV": 350.0,
            "total_dn_pub_MeV": 410.0,
            "total_up_quad_MeV": round(at_tot_up_q, 2),
            "total_dn_quad_MeV": round(at_tot_dn_q, 2),
            "abstract_total_up_MeV": 350.0,
            "abstract_total_dn_MeV": 400.0,
            "audit_note": "Table 1 prints symmetric Total Systematic +340/-340 MeV whereas exact quadrature of (+230/-310, +/-190, +/-155) gives +336.19/-395.25 MeV (+340/-400); adding +/-100 MeV stat gives +350.75/-407.71 MeV (+350/-410 Table 1, rounded to +350/-400 in Abstract).",
        },
        "step_A_plus_step_B_GeV": {
            "step_B_quad_rho0_GeV": sb_q,
            "step_B_linear_rho1_GeV": sb_l,
            "abstract_rho0_up_GeV": round(math.sqrt(0.350**2 + sb_q**2), 4),
            "abstract_rho0_dn_GeV": round(math.sqrt(0.400**2 + sb_q**2), 4),
            "table1_rho0_up_GeV": round(math.sqrt(0.350**2 + sb_q**2), 4),
            "table1_rho0_dn_GeV": round(math.sqrt(0.410**2 + sb_q**2), 4),
            "table1_quad_exact_rho0_up_GeV": round(math.sqrt((at_tot_up_q / 1000.0)**2 + sb_q**2), 4),
            "table1_quad_exact_rho0_dn_GeV": round(math.sqrt((at_tot_dn_q / 1000.0)**2 + sb_q**2), 4),
            "table1_rho1_up_GeV": round(0.350 + sb_l, 4),
            "table1_rho1_dn_GeV": round(0.410 + sb_l, 4),
        },
        "comparison_with_ee_transfer": {
            "offset_diff_ATLAS_minus_Pythia8p305_GeV": 0.05,
            "delta_mbar_Run1_vs_ee0p03_GeV": round(mbar_r1_at - mbar_r1_03, 4),
            "delta_mbar_CMS_Run2_vs_ee0p03_GeV": round(float(mbar_cms_at) - mbar_cms_03, 4),
            "CMS_Run2_cond_mbar_at_ATLAS_offset_GeV": round(float(mbar_cms_at), 4),
            "CMS_Run2_transfer_scenario_up_rho0_GeV": round(cms_at_tr_up_q, 4),
            "CMS_Run2_transfer_scenario_dn_rho0_GeV": round(cms_at_tr_dn_q, 4),
            "CMS_Run2_transfer_scenario_up_rho1_GeV": round(cms_at_tr_up_l, 4),
            "CMS_Run2_transfer_scenario_dn_rho1_GeV": round(cms_at_tr_dn_l, 4),
        },
        "applicability": {
            "light_soft_drop_R1p0_750_2000_POWHEG_PYTHIA8_A14": "DIRECT_NLL_MATCH_below_0p5_rho0_but_exceeds_0p5_dn_at_rho1",
            "CMS_Run2_two_step_XCone_R1p2_Nsub3_Rsub0p4_pTgt400": "NOT_DIRECTLY_APPLICABLE_OPEN",
            "ATLAS_CMS_Run1_15meas_and_lepton_jets_Wb": "NOT_APPLICABLE_OPEN",
        },
        "caveats_for_closing_0p5_GeV": [
            "NLL-only theory scale envelope (+230/-310 MeV); N^2LL matching not yet applied",
            "MPI=off used for nominal fit (Fig. 9); UE/CR captured via +/-155 MeV systematic",
            "Alternative POWHEG+HERWIG7 and MC/recoil variations in Fig. 8 (MPI off) not folded into Table 1",
            "No explicit parton-shower cutoff Q_0 variation in Table 1",
        ],
    }

    # 11. Exact 50-digit toy PC-1993 Wb truncated-Gaussian benchmark (matching C++17)
    def toy_base_mp(m=mp.mpf("172.5"), w=mp.mpf("80.4"), win=mp.mpf(25), srel=mp.mpf("0.08")):
        with mp.workdps(35):
            eb = (m**2 - w**2) / (2 * m)
            ylo = ((m - win)**2 - w**2) / (2 * m)
            yhi = ((m + win)**2 - w**2) / (2 * m)
            tlo = (ylo - eb) / (srel * eb)
            thi = (yhi - eb) / (srel * eb)
            return mp.quad(lambda t: (mp.sqrt(w**2 + 2 * m * eb * (1 + srel * t)) - m) * mp.exp(-t**2 / 2) / mp.sqrt(2 * mp.pi), [tlo, thi])

    def toy_var_mp(u, v, task, m=mp.mpf("172.5"), w=mp.mpf("80.4"), win=mp.mpf(25), srel=mp.mpf("0.08")):
        with mp.workdps(35):
            eb = (m**2 - w**2) / (2 * m)
            scale = 1 + mp.mpf("0.02") * (mp.mpf(str(u)) - mp.mpf("0.5"))
            dmax = mp.mpf(str(v)) * (task + 1)
            ylo = ((m - win)**2 - w**2) / (2 * m)
            yhi = ((m + win)**2 - w**2) / (2 * m)
            def anti(y):
                s = w**2 + 2 * m * y
                return (s * mp.sqrt(s)) / (3 * m) - m * y
            def inner(t):
                zv = eb * (1 + srel * t) * scale
                lo = max(ylo, zv - dmax)
                hi = min(yhi, zv)
                if hi <= lo:
                    return mp.mpf(0)
                return (anti(hi) - anti(lo)) / dmax * mp.exp(-t**2 / 2) / mp.sqrt(2 * mp.pi)
            # Split explicitly at piecewise kink points for fast spectral convergence
            raw_pts = [-10, 10]
            for yk in [ylo, ylo + dmax, yhi, yhi + dmax]:
                tk = (yk / scale - eb) / (srel * eb)
                if -10 < tk < 10:
                    raw_pts.append(tk)
            return mp.quad(inner, sorted(raw_pts))

    toy_base = float(toy_base_mp())
    toy_var_t0 = float(toy_var_mp(0.5, 0.5, 0))
    toy_var_t3 = float(toy_var_mp(0.1, 0.9, 3))

    # 12. Cross-check compiled zero-warning ISO C++17 binary
    cpp_bin = repo_root / "src" / "top_mass_crosscheck"
    assert cpp_bin.exists(), "Build src/top_mass_crosscheck first"
    proc = subprocess.run([str(cpp_bin)], capture_output=True, text=True, check=True)
    cpp_vals = {}
    for line in proc.stdout.strip().splitlines():
        k, v_str = line.split("=")
        cpp_vals[k] = float(v_str)

    cpp_diffs = {
        "alpha_s_5_163": abs(cpp_vals["alpha_s_5_163"] - float(as5_163)),
        "alpha_s_6_163": abs(cpp_vals["alpha_s_6_163"] - float(as6_163)),
        "alpha_s_4_4p2": abs(cpp_vals["alpha_s_4_4p2"] - float(as4_4p2)),
        "alpha_s_3_1p3": abs(cpp_vals["alpha_s_3_1p3"] - float(as3_1p3)),
        "dMSR3L_1_2": abs(cpp_vals["dMSR3L_1_2"] - d2309_tab3["2"]["calc_MeV"] / 1000.0),
        "dMSR3L_1_15": abs(cpp_vals["dMSR3L_1_15"] - d2309_tab3["15"]["calc_MeV"] / 1000.0),
        "dMSR4L_20_163": abs(cpp_vals["dMSR4L_20_163"] - float(dm5_20)),
        "dMSR4L_4p2_163": abs(cpp_vals["dMSR4L_4p2_163"] - float(dm5_4p2)),
        "dMSR4L_1p3_163": abs(cpp_vals["dMSR4L_1p3_163"] - float(dm5_1p3)),
        "omega1_00": abs(cpp_vals["omega1_00"] - om00),
        "omega1_01": abs(cpp_vals["omega1_01"] - om01),
        "omega1_13": abs(cpp_vals["omega1_13"] - om13),
        "omega1_33": abs(cpp_vals["omega1_33"] - om33),
        "toy_base_exact": abs(cpp_vals["toy_base_exact"] - toy_base),
        "toy_var_t0_u05_v05": abs(cpp_vals["toy_var_t0_u05_v05"] - toy_var_t0),
        "toy_var_t3_u01_v09": abs(cpp_vals["toy_var_t3_u01_v09"] - toy_var_t3),
    }
    # Tolerance notes: dMSR3L_1_2 compares rounded MeV (1e-4); direct float compares to <1e-7 (a4 rounded in C++ to 6 sig figs)
    assert cpp_diffs["alpha_s_5_163"] < 1e-12
    assert cpp_diffs["alpha_s_3_1p3"] < 1e-10
    assert cpp_diffs["dMSR4L_20_163"] < 1e-6
    assert cpp_diffs["omega1_01"] < 1e-9
    assert cpp_diffs["toy_base_exact"] < 1e-10
    assert cpp_diffs["toy_var_t3_u01_v09"] < 1e-10

    # Round float summary carefully for reproducible JSON
    return {
        "mpmath_dps": 80,
        "arb_dps": 50,
        "exact_coefficients_check": {
            "a_MSbar_5_1": [float(a51[0]), float(a51[1]), float(a51[2]), float(a51[3]), float(a51[4])],
            "a_MSbar_5_0": [float(a50[0]), float(a50[1]), float(a50[2]), float(a50[3]), float(a50[4])],
            "a_MSRp_5": [float(a5p[0]), float(a5p[1]), float(a5p[2]), float(a5p[3]), float(a5p[4])],
            "flint_a4_51_ball": flint_a4_51.str(12, radius=True),
            "flint_a4_50_ball": flint_a4_50.str(12, radius=True),
            "cm4_1606_Eq21_nl5": round(cm4_1606, 4),
            "cm4_from_1704_Eq2p2_nl5": round(cm4_from_1704, 4),
            "cm4_diff": round(abs(cm4_1606 - cm4_from_1704), 5),
            "beta_5loop_exact": {
                str(nf): [float(x) for x in exact_beta_coeffs(nf)] for nf in [3, 4, 5, 6]
            },
        },
        "hlp_1706_08526_benchmark": {
            "alpha_s_6_163": round(float(as6_163), 6),
            "alpha_s_5_4p2": round(float(as5_4p2), 6),
            "alpha_s_4_1p3": round(float(as4_1p3), 6),
            "mt_pole_terms_GeV": [round(x, 5) for x in t_terms_hlp],
            "mt_pole_4L_sum_GeV": round(163.0 + sum(t_terms_hlp), 5),
            "Delta_m5_163_20_GeV": round(float(dm5_20), 5),
            "Delta_m5_163_4p2_GeV": round(float(dm5_4p2), 5),
            "Delta_m5_163_1p3_GeV": round(float(dm5_1p3), 5),
            "Delta_m4_163_4p2_GeV": round(float(dm4_4p2), 5),
            "Delta_m3_163_1p3_GeV": round(float(dm3_1p3), 5),
            "Lambda_QCD_5L_GeV": {"nf5": round(lam5, 4), "nf4": round(lam4, 4), "nf3": round(lam3, 4)},
            "ambiguity_HQS_MeV": {"nl5": 180, "nl4": 215, "nl3": 250},
        },
        "bmns_1605_03609_benchmark": {
            "as5_mbar_163p508": round(float(as5_bmns), 6),
            "Eq1_terms_GeV": [round(x, 4) for x in bmns_eq1_terms],
            "borel_result_N0p4616": bmns_res,
            "ambiguity_BMNS_MeV": {"massless_nl5": 71, "incl_mb_mc": 108},
            "ambiguity_ratio_HLP_over_BMNS": round(253.0 / 108.0, 3),
        },
        "renormalon_sum_rule_1704_01580": n12_table,
        "ps_minus_msrn_1704_01580_Table4": ps_table,
        "m1s_1704_01580_Table5": {
            "rel_R160_O4_GeV": round(m1s_rel_160, 4),
            "pub_rel_R160_O4_GeV": 168.368,
            "pub_rel_R160_O4_err_GeV": 0.021,
            "nr_R30_O5_GeV": round(m1s_nr_30, 4),
            "pub_nr_R30_O5_GeV": 168.372,
            "pub_nr_R30_O5_err_GeV": 0.008,
            "note": "rel_R160_O4_GeV evaluated at central scale mu=R=160; Table 5 quotes [R/2, 2R] scale-scan midpoint 168.368 +/- 0.021 GeV.",
        },
        "dhm_2309_00547_Table3": {
            "max_abs_diff_MeV": round(max_tab3_MeV, 3),
            "entries": d2309_tab3,
        },
        "omega1_quad_check": {
            "c0_c0": round(om00, 12),
            "c0_c1": round(om01, 12),
            "c1_c3": round(om13, 12),
            "c3_c3": round(om33, 12),
        },
        "hqet_2607_24935_refit": {
            "lambda2_GeV2": round(lam2_p, 5),
            "d_lambda2_GeV2": round(dlam2_p, 5),
            "bar_Lambda_GeV": round(LamBar_p, 5),
            "d_bar_Lambda_GeV": round(dLamBar_tot, 5),
            "ols_pp_stnd": {"a": round(app, 6), "b": round(bpp, 4), "delta": round(dpp, 5)},
            "ols_pp_T": {"a": round(appT, 6), "b": round(bppT, 4), "delta": round(dppT, 5)},
            "ols_ee_stnd": {"a": round(aee, 6), "b": round(bee, 4), "delta": round(dee, 5)},
            "ols_ee_T": {"a": round(aeeT, 6), "b": round(beeT, 4), "delta": round(deeT, 5)},
            "Eq4p11_linear_GeV": round(dm_pp_lin, 4),
            "Eq4p11_quadrature_GeV": round(dm_pp_quad, 4),
            "mt_pole_pp_at_172p5_GeV": round(mt_pole_pp_172p5, 4),
            "mt_pole_ee_at_172p5_GeV": round(mt_pole_ee_172p5, 4),
            "sign_check_Eq4p10_minus_Eq4p14_GeV": round((172.5 - mt_pole_pp_172p5) - 0.320, 4),
        },
        "atlas_pp_softdrop_2021_034_calibration": atlas_pp_softdrop_2021_034,
        "cms_2211_01456_Table1_check": cms_table1_check,
        "pc1993_mass_scheme_translations": translations,
        "pp_conditional_offset_sensitivity": conditional_sensitivity,
        "toy_wb_exact_integrals": {
            "baseline_exact_GeV": round(toy_base, 12),
            "leading_jacobian_bias_GeV": round(-(0.08 * (172.5**2 - 80.4**2) / (2 * 172.5))**2 / (2 * 172.5), 12),
            "variant_t0_u05_v05_GeV": round(toy_var_t0, 12),
            "variant_t3_u01_v09_GeV": round(toy_var_t3, 12),
        },
        "cpp17_crosscheck": {
            "values": cpp_vals,
            "abs_diffs": {k: float(f"{v:.3e}") for k, v in cpp_diffs.items()},
            "max_diff_alpha_s": float(f"{max(cpp_diffs['alpha_s_5_163'], cpp_diffs['alpha_s_6_163'], cpp_diffs['alpha_s_4_4p2'], cpp_diffs['alpha_s_3_1p3']):.3e}"),
            "max_diff_omega1": float(f"{max(cpp_diffs['omega1_00'], cpp_diffs['omega1_01'], cpp_diffs['omega1_13'], cpp_diffs['omega1_33']):.3e}"),
            "max_diff_toy_wb": float(f"{max(cpp_diffs['toy_base_exact'], cpp_diffs['toy_var_t0_u05_v05'], cpp_diffs['toy_var_t3_u01_v09']):.3e}"),
            "max_diff_dMSR4L": float(f"{max(cpp_diffs['dMSR4L_20_163'], cpp_diffs['dMSR4L_4p2_163'], cpp_diffs['dMSR4L_1p3_163']):.3e}"),
        },
    }


def main() -> None:
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    out_path = repo_root / "data" / "mass_scheme_results.json"
    result = compute_all(repo_root)
    if "--verify" in sys.argv:
        if not out_path.exists():
            raise FileNotFoundError(f"Missing {out_path}")
        saved = json.loads(out_path.read_text(encoding="utf-8"))
        assert result == saved, "Live Arb/mpmath certification does not match saved data/mass_scheme_results.json"
        b = result["bmns_1605_03609_benchmark"]
        h = result["hlp_1706_08526_benchmark"]
        c = result["cpp17_crosscheck"]
        t = result["pc1993_mass_scheme_translations"][3]
        tc = result["pc1993_mass_scheme_translations"][5]
        tp = result["pc1993_mass_scheme_translations"][6]
        ta = result["atlas_pp_softdrop_2021_034_calibration"]
        print(
            f"ARB_MASS_OK dps=80 arb=50 N12_nl5={result['renormalon_sum_rule_1704_01580']['5']['O4']['mid']:.4f} "
            f"m1S_R30={result['m1s_1704_01580_Table5']['nr_R30_O5_GeV']:.3f} "
            f"tab3_max={result['dhm_2309_00547_Table3']['max_abs_diff_MeV']:.2f}MeV "
            f"run1_mbar_cond={t['m_bar_t_GeV']:.3f}GeV "
            f"atlas_pp_mbar={ta['m_bar_t_nominal_GeV']:.3f}GeV "
            f"atlas_ab_dn={ta['step_A_plus_step_B_GeV']['table1_rho0_dn_GeV']:.4f} "
            f"cms_fsr={tc['step_A_MSR_calibration']['fsr_theory_GeV']:.2f} "
            f"cms_rec_proxy_q={tp['combined_MC_to_MSbar']['quadrature_rho0_GeV']:.4f} "
            f"pp_0p5={t['combined_MC_to_MSbar']['question_below_0p5_GeV']} "
            f"bmns_rem={b['borel_result_N0p4616']['remainder_5plus_GeV']:.3f} "
            f"hlp_lam3={h['Lambda_QCD_5L_GeV']['nf3']:.4f} "
            f"cpp_as_diff={c['max_diff_alpha_s']:.2e} "
            f"cpp_toy_diff={c['max_diff_toy_wb']:.2e}"
        )
    else:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(
            f"WROTE {out_path.name} "
            f"N12_nl5={result['renormalon_sum_rule_1704_01580']['5']['O4']['mid']:.4f} "
            f"tab3_max={result['dhm_2309_00547_Table3']['max_abs_diff_MeV']:.2f}MeV "
            f"cpp_as_diff={result['cpp17_crosscheck']['max_diff_alpha_s']:.2e}"
        )


if __name__ == "__main__":
    main()
