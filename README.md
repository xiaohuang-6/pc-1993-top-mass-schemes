# PC-1993: Relating the Reconstructed Monte Carlo Top-Quark Decay Mass to Short-Distance QCD Mass Schemes

**Problem:** [PC-001993](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001993) — *Relating the reconstructed Monte Carlo top-quark decay mass to short-distance QCD mass schemes* (High-energy physics / `qcd-and-hadrons`; `has_checker: false`)  
**Claim status:** **`partial result`** (does not perform full event-level LHC $pp \to t\bar t \to WbWb$ Pythia/Herwig/Sherpa/Powheg+`bb4l` detector simulation, compute the 5-loop pole–$\overline{\mathrm{MS}}$ coefficient, or resolve the full $pp$ hadronization/CR/MPI/shower-cutoff interplay from first principles)  
**Author:** Xiao Huang (`xiaohuang-6`, Duke University, ORCID `https://orcid.org/0000-0002-8680-7029`)

## Key Results Summary

1. **Exact 28/28 zero-residual SymPy symbolic certification (`data/symbolic_proofs.json`):** Using PDF-printed equation numbers only, proves 2-jettiness/sJM/mJM threshold and soft-rescaling relations (`arXiv:2309.00547v2` Eqs. `(2.2)`, `(2.8)`, `(3.51)–(3.54)`, `(A.4)`), exact rational $\Omega_1$ shape-function basis orthonormality and all 10 matrix coefficients of Eq. `(3.15)` (matching to `4.65e-9`, e.g., $c_0^2 = 1/2$, $c_0 c_1 = 35\sqrt{3}/128$), 4-loop $R$-evolution anomalous dimension and $\beta_0$/LL factorial collapse (`arXiv:1704.01580v3` Eqs. `(3.1)–(3.2)`, `(3.4)`, `(3.6)`), exact renormalon sum-rule $\hat b_{1..4}$, $g_{0..3}$, $S_{0..3}$, and scale-variation $S'_{0..3}$ identities (Eqs. `(4.11)`, `(A.4)–(A.5)`, `(A.13)–(A.15)`, `(A.18)`), $b$HQET current anomalous-dimension cancellation and gap-1/2/3 conversions (`2309.00547v2` Eqs. `(B.8)–(B.9)`, `(B.20)–(B.24)`), exact 3-loop decoupling `c_2=11/72` and `c_3` (`1704.01580v3` Eq. `(A.7)`), relativistic $O(\alpha_s^3)$ and NR $O(\alpha_s^5)$ $1S\leftrightarrow\mathrm{MSR}$ inversions (Eqs. `(5.4)–(5.5)`, `(C.4)–(C.5)`), HQET $T/B$-meson subtraction (`2607.24935v2` Eqs. `(3.2)–(3.6)`, `(3.13)`), and the exact nonlinear $Wb$ reconstruction Jacobian expansion behind the legacy toy archive.
2. **80-dps `mpmath` / 50-digit `python-flint` Arb + zero-warning ISO C++17 certification (`data/mass_scheme_results.json`):**
   - Exact 5-loop QCD $\beta_0\text{–}\beta_4$ (`1606.08659v2` Eq. `(5)`) and exact analytical 1–3-loop + 4-loop Arb-ball pole–$\overline{\mathrm{MS}}$ coefficients (`1606.06754v2` Eq. `(21)` `c_m^{(4)}(n_l=5,n_h=1) = 839.1349` vs `1704.01580v3` Eq. `(2.2)` `839.1629`, diff `0.028` inside 4-loop radius `1.65`).
   - Benchmarks: `1706.08526v2` Eq. `(1.1)` (`163 + 7.50395 + 1.60052 + 0.49405 + 0.19440 = 172.79291` GeV vs `172.7930` GeV; $\Lambda_{\rm QCD}^{(5,4,3)} = 0.1661, 0.2249, 0.2534$ GeV), `1605.03609v2` Eq. `(4.13)` (Borel remainder `0.2525` GeV vs `0.250` GeV; ambiguity `0.07090` GeV vs `0.071` GeV; minimal term at $j=8$, HLP/BMNS ratio `2.343` incl. $m_{b,c}$), `1704.01580v3` Table 1 ($N_{1/2}(5,4,3) = 0.4461(238), 0.4917(164), 0.5256(119)$), Table 4 ($m_t^{\rm PS}-m_t^{\rm MSRn}$ at $R=40,80,160$ GeV and $\mu/\mu_f=1$ vs $1/5$, retardation shift `19.4–32.9 MeV`), Table 5 ($m_t^{\rm 1S}(R=30) = 168.3712$ GeV vs `168.372 ± 0.008` GeV; relativistic $R=160$ central scale `168.3889` GeV vs `[R/2,2R]` midpoint `168.368 ± 0.021` GeV), and `2309.00547v2` Table 3 (all 11 points $R=2\text{–}15$ GeV match within **`0.485 MeV`**).
   - ISO C++17 cross-check (`g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`): `max |Δα_s| = 1.832e-15`, `max |Δ(Δm_MSR^4L)| = 6.801e-10 GeV`, `max |ΔΩ_1| = 5.165e-13`, `max |ΔI_toy| = 3.122e-11 GeV`.
3. **Master scheme translation & answer to the `<0.5 GeV` question:**

| Benchmark / Scenario | $m_t^{\rm MC}$ [GeV] | $m_t^{\rm MSR}(1)$ [GeV] | $m_t^{\rm MSR}(2)$ [GeV] | $\overline{m}_t(\overline{m}_t)$ [GeV] | $m_t^{\rm PS}(20)$ [GeV] | $m_t^{\rm 1S}(30)$ [GeV] | $m_t^{\rm pole,4L}$ (`+5+`) [GeV] | Interp. Quad (Linear) [GeV] | `<0.5 GeV` (Quad)? |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| Pythia 8.305 ($e^+e^-$ 2-jettiness) | 173.00 | 172.97 | 172.800 | 163.157 | 171.253 | 171.667 | 172.957 (173.261) | **0.238** (0.359) | Yes |
| Herwig 7.2 ($e^+e^-$ 2-jettiness) | 173.00 | 172.88 | 172.710 | 163.071 | 171.163 | 171.578 | 172.867 (173.171) | **0.274** (0.399) | Yes |
| Sherpa 2.2.11 ($e^+e^-$ 2-jettiness) | 173.00 | 172.81 | 172.640 | 163.004 | 171.093 | 171.508 | 172.797 (173.101) | **0.238** (0.359) | Yes |
| ATLAS+CMS Run 1 direct $Wb/\ell+j$ (`2402.08713v2`) | 172.52 ± 0.33 | 172.49 | 172.320 | 162.699 | 170.773 | 171.190 | 172.478 (172.782) | **0.510** (1.229) | **No** |
| PDG 2024 direct world avg | 172.56 ± 0.31 | 172.53 | 172.360 | 162.738 | 170.813 | 171.229 | 172.518 (172.822) | **0.510** (1.229) | **No** |
| CMS Run 2 boosted jet mass (`2211.01456v2`) | 173.06 ± 0.84 | 173.03 | 172.860 | 163.214 | 171.313 | 171.727 | 173.017 (173.321) | **0.353** (0.869) | Yes (not linear) |
| Light soft-drop target (`1708.02586v2` scenario) | 172.52 ± 0.33 | 172.49 | 172.320 | 162.699 | 170.773 | 171.190 | 172.478 (172.782) | **0.406** (0.849) | Conditional (not linear) |

   **Answer:** *In $e^+e^-$ 2-jettiness calibration, yes* (`0.24–0.27 GeV` quadrature, `0.36–0.40 GeV` linear). *For current ungroomed LHC direct $Wb/\ell+j$ reconstruction, **not yet*** (`0.510 GeV` quadrature, `1.229 GeV` linear envelope once color reconnection, dipole recoil, UE/MPI, and $pp$ non-$e^+e^-$ residuals are included). Reducing it reliably below `0.5 GeV` at the LHC requires dedicated $pp$ groomed-observable calibrations (e.g., light soft drop) matched to NLO+N$^2$LL with controlled CR/recoil models.
4. **Forensic audit of the legacy 32,768-row exploratory archive (`data/legacy_archive_summary.json`):** The prior `solve.cpp` simulates only a toy rest-frame $b$-jet energy smearing plus additive loss (no QCD schemes, $\alpha_s$, renormalon, CR, $\Gamma_t$, or $Q_0$). All `32,768/32,768` baseline rows are negative (`a_mean = -0.084537` to `-0.084825 GeV` vs exact truncated-Gaussian `-0.084646 GeV`, leading Jacobian bias $-\sigma_{E_b}^2/(2m_t) = -0.084555$ GeV), causing `4,350` ratio sign flips and `12,890` rows with $|b/a| > 10$.
5. **Computed primary-source audit (`data/primary_source_audit.json`, zero hardcoded booleans):** `8/13` `checked_by_calculation` passing, `5` genuine PDF-verified discrepancies (`CALC-7` `2309.00547v2` Eq. `(B.19)` sign typo on $s_{10}$; `CALC-8` `2607.24935v2` Eq. `(3.6)` spurious $+m_t$; `CALC-9` `2607.24935v2` Eq. `(4.11)` linear vs quadrature error sum; `CALC-10` `2607.24935v2` Table 3 vs Eq. `(4.14)` sign reversal; `CALC-13` `2309.00547v2` Sec. 3.2.1 missing $R$ factor), plus `7` `manual_reading_only` items (including `2607.24935v2` Eq. `(4.16)` missing `^2` in $m_W^2/m_t^2$, and `2309.00547v2` Sec. 7 `"200 GeV"` / Sec. 8 `"460 MeV"`). A LaTeXML-only HTML artifact (`171.77 ± 37 GeV`) was ruled out against the PDF (`(171.77 ± 0.37) GeV`) and excluded.

## Reproducibility

```bash
bash verify.sh
```

`verify.sh` checks `python3 -O` refusal, zero bytecode before/after, `manifest.json` SHA-256 integrity, zero-warning ISO C++17 build, live 28/28 SymPy symbolic proofs, live 80-dps `mpmath` / 50-digit Arb mass-scheme & C++17 cross-check, legacy archive summary verification, computed primary-source audit, 22/22 real math/code/manifest tamper rejections, and privacy leak scan (`LEAK_HITS=0`). Offline replay requires no PDFs, LaTeX sources, or raw legacy JSON archives.

## Repository Layout

- `proof.md` — Complete derivations, scheme relations, tables, legacy audit, uncertainty budget, and primary-source discrepancy log (PDF-printed equation numbers only).
- `log.md` — Engineering and Slurm verification log, including bugs caught and resolved.
- `verify.sh` — End-to-end offline verification script.
- `manifest.json` — SHA-256 manifest of all tracked repository files (excluding `manifest.json`, `check_output.txt`, and ephemeral compiled binary).
- `check_output.txt` — Saved byte-exact `bash verify.sh` output from Slurm double-run certification.
- `src/` — `exact_symbolic_proofs.py`, `arb_mass_schemes.py`, `top_mass_crosscheck.cpp`, `audit_archive.py`, `audit_primary_sources.py`, `tamper_suite.py`, `build_manifest.py`.
- `data/` — `symbolic_proofs.json`, `mass_scheme_results.json`, `legacy_archive_summary.json`, `primary_source_audit.json`.
- `trace/events.jsonl` — Redacted `pc-trace/1` engineering trajectory.
- `LICENSE` — Dual license: Apache-2.0 (code) and CC BY 4.0 (prose and summary data). No third-party PDFs, `.tex` sources, or raw exploratory archives are redistributed.
