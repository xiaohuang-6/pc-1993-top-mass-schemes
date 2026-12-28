# Complete Derivations, Certified Computations, and Primary-Source Audit for PC-1993

**Problem:** PC-001993 — *Relating the reconstructed Monte Carlo top-quark decay mass to short-distance QCD mass schemes*  
**Scope:** Strictly **`partial result`**. All equation references cite **PDF-printed equation numbers** verified directly against the original papers (no HTML/LaTeXML sequential renumbering). No third-party PDFs, `.tex` sources, or raw exploratory archive files are redistributed.

---

## 1. Exact Short-Distance Mass Scheme Conversions and 5-Loop $\beta$ Function

### 1.1 Conventions and exact 5-loop QCD $\beta$ function

With $a_s \equiv \alpha_s^{(n_f)}(\mu)/(4\pi)$ and $\mu\,d\alpha_s/d\mu = -2\alpha_s \sum_{j\ge 0} \beta_j a_s^{j+1}$, our verified implementation encodes exact $\mathrm{SU}(3)$ $\beta_0,\dots,\beta_4$ from Baikov, Chetyrkin, and Kühn (`arXiv:1606.08659v2` Eq. `(5)`). Evaluating $\beta_j/4^{j+1}$ confirms every printed ratio $\bar\beta_4 = \beta_4/\beta_0$ in `1606.08659v2`:

| $n_f$ | $\beta_0$ | $\beta_1$ | $\beta_2$ | $\beta_3$ | $\beta_4$ | $\bar\beta_4 = \beta_4/\beta_0$ (printed) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 9.0000 | 64.0000 | 643.8333 | 12090.3781 | 130377.9068 | 56.5876 (`56.59`) |
| 4 | 8.3333 | 51.3333 | 406.3519 | 8035.1864 | 58310.5540 | 27.3331 (`27.33`) |
| 5 | 7.6667 | 38.6667 | 180.9074 | 4826.1563 | 15470.6122 | 7.8824 (`7.88`) |
| 6 | 7.0000 | 26.0000 | $-32.5000$ | 2472.2837 | 271.4284 | 0.1515 (`0.15`) |

Exact 3-loop threshold decoupling $\alpha_s^{(n_\ell)}(\overline{m}_Q) = \alpha_s^{(n_\ell+1)}(\overline{m}_Q)[1 + c_2(\alpha_s/\pi)^2 + c_3(\alpha_s/\pi)^3]$ is verified symbolically in `SYM-22` (`1704.01580v3` Eq. `(A.7)`): $c_2 = 11/72 = 0.152778$, $c_3 = 564731/124416 - (82043/27648)\zeta_3 - (2633/31104)n_\ell = 0.972057 - 0.0846515\,n_\ell$.

### 1.2 1–4-loop pole–$\overline{\mathrm{MS}}$ and MSRn/MSRp relations

Using exact analytical $z_m^{(1,2,3)}(n_\ell,n_h)$ from `arXiv:1606.06754v2` App. B inverted from $\mu = M$ to $\mu = \overline{m}(\overline{m})$ via 3-loop running in 80-dps `mpmath`, we reproduce the exact coefficients $a_n^{\overline{\mathrm{MS}}}(n_\ell,n_h)$ of `1704.01580v3` Eq. `(2.2)`:
- $n_\ell=5, n_h=0$: $a_1 = 16/3$, $a_2 = 130.127913$, $a_3 = 4582.535245$, $a_4 = 214097.5 \pm 420.0$ (50-digit Arb ball `[2.14e+5 +/- 5.18e+2]` including $1.23\times$ safety rounding).
- $n_\ell=5, n_h=1$: $a_2 = 131.784987$ ($a_2^{(5,1)} - a_2^{(5,0)} = 1.657074$ vs printed `1.65707`), $a_3 = 4712.740193$, $a_4 = 214825.7 \pm 421.1$.
- **Cross-check between PRD 94 (`1606.06754v2` Eq. `(21)`) and JHEP 04 (`1704.01580v3` Eq. `(2.2)`):** Note that `1606.06754v2` Eq. `(21)` includes the single heavy-quark loop ($n_h = 1$). Converting $a_4^{\overline{\mathrm{MS}}}(5,1)/4^4 = 839.1629$ matches $c_m^{(4)}(n_\ell=5) = 839.1349$ to **`0.0280`** (well inside the 4-loop uncertainty `1.65`; `CALC-2` PASS).
- Practical MSR (`MSRp`, $n_h=1$ decoupled via Eq. `(A.7)` into $\alpha_s^{(5)}$): $a_{1..4}^{\rm MSRp}(5) = [5.333333, 131.784987, 4699.703156, 213994.084]$.

### 1.3 4-loop $R$-evolution, $N_{1/2}(n_\ell)$ renormalon sum rule, and scheme benchmarks

In `SYM-11` and `SYM-12`, SymPy proves zero residual for the 4-loop $R$-evolution anomalous dimension $\gamma_n^R = a_{n+1} - 2\sum_{j=0}^{n-1}(n-j)\beta_j a_{n-j}$ (`1704.01580v3` Eqs. `(3.1)–(3.2)`) and the exact collapse of the all-order $\beta_0$/LL factorial series to $a_1 R a_s$ under $d/d\ln R$ (Eqs. `(3.4)`, `(3.6)`). In `SYM-13`–`SYM-17`, SymPy proves exact equivalence of closed-form and recursive $\hat b_{1..4}$, $g_{0..3}$, $S_{0..3}$, and scale-variation $S'_{0..3}$ (`1704.01580v3` Eqs. `(4.11)`, `(A.4)–(A.5)`, `(A.13)–(A.15)`, `(A.18)`), confirming **zero residual** in $S'_2, S'_3$ (`CALC-12` PASS).

Certified benchmark reproductions (`data/mass_scheme_results.json`):
- **HLP (`arXiv:1706.08526v2` Eq. `(1.1)`):** For $\overline{m}_t = 163$ GeV, $\alpha_s^{(5)}(M_Z=91.187) = 0.1180$: $\alpha_s^{(6)}(163)=0.108471$, $\alpha_s^{(5)}(4.2)=0.224305$, $\alpha_s^{(4)}(1.3)=0.382422$; $m_t^{\rm pole,4L} = 163 + 7.50395 + 1.60052 + 0.49405 + 0.19440 = 172.79291$ GeV (printed `172.7930` GeV, diff `9e-5` GeV; `CALC-4` PASS). 5-loop $\Lambda_{\rm QCD}^{(5,4,3)} = 0.1661, 0.2249, 0.2534$ GeV (printed $n_f=3$: `253 MeV`).
- **Renormalon sum rule (`1704.01580v3` Table 1 & Eqs. `(4.12)–(4.14)`):** Scanning $\lambda \in [0.5, 2.0]$ at 4 loops yields $N_{1/2}(3) = 0.5256 \pm 0.0119$ (pub `0.526 ± 0.016`), $N_{1/2}(4) = 0.4917 \pm 0.0164$ (pub `0.492 ± 0.020`), $N_{1/2}(5) = 0.4461 \pm 0.0238$ (pub `0.446 ± 0.024`; `CALC-1` PASS).
- **PS–MSRn & retardation IR shift (`1704.01580v3` Table 4, $n_\ell=5$):** $m_t^{\rm PS}(R) - m_t^{\rm MSRn}(R)$ at $O(\alpha_s^3)$, $O(\alpha_s^4;\mu/\mu_f=1)$, and $O(\alpha_s^4;\mu/\mu_f=1/5)$:
  - $R=40$ GeV: `0.1078`, `0.0847`, `0.1042` GeV (shift `+19.4 MeV`; pub `0.105(3)`, `0.081(11)`, `0.103(1)`).
  - $R=80$ GeV: `0.1714`, `0.1421`, `0.1668` GeV (shift `+24.7 MeV`; pub `0.168(3)`, `0.138(13)`, `0.166(2)`).
  - $R=160$ GeV: `0.2793`, `0.2403`, `0.2731` GeV (shift `+32.9 MeV`; pub `0.275(5)`, `0.236(15)`, `0.272(2)`).
- **1S mass (`1704.01580v3` Table 5, input $m_t^{\rm MSRp}(160)=160$ GeV):** Exact inversion identities verified symbolically (`SYM-23` relativistic $O(\alpha_s^3)$, `SYM-24` NR $O(\alpha_s^5)$). Numerically, NR $R=30$ GeV at $O(\alpha_s^5)$ yields **`168.3712` GeV** (pub `168.372 ± 0.008`, diff `0.8 MeV`; `CALC-3` PASS). Relativistic $R=160$ GeV at central scale $\mu=160$ GeV gives `168.3889` GeV (Table 5 reports the $[R/2,2R]$ scale-scan midpoint `168.368 ± 0.021` GeV).
- **DHM 3-loop $R$-evolution (`2309.00547v2` Table 3, $\alpha_s^{(5)}(91.188)=0.1180$):** All 11 entries $R=2,3,4,5,6,7,8,9,10,12,15$ GeV match within **`0.485 MeV`** (`CALC-5` PASS).

---

## 2. Reconciling the BMNS vs. HLP Top Pole-Mass Renormalon Ambiguities

Using BMNS (`arXiv:1605.03609v2`) normalization $N_m = 0.4616$ (Table 1 / Eq. `(3.8)`) at $\overline{m}_t = 163.508$ GeV, $\alpha_s^{(5)}(\overline{m}_t) = 0.108531$ with $b = b_1/(2b_0^2) = 0.328922$, $s_1 = 0.007826$, $s_2 = 0.072120$, $s_3 = 0.023087$, our 80-dps Borel integral reproduces:
- Minimal asymptotic term at order **$j=8$**: $\tilde c_8 \alpha_s^8 = 0.0008569$ (Table 2: `0.000854`), followed by $j=9$: `0.0009447` (`0.000942`) and $j=10$: `0.0011666` (`0.001164`).
- 5th-and-higher-order principal-value remainder: **`0.2525` GeV** (Eq. `(4.13)`: `0.250 GeV`).
- Ambiguity $|\mathrm{Im}\,\mathcal{B}|/\pi$: **`0.07090` GeV** (Eq. `(4.13)`: **`0.071 GeV`**; diff `0.1 MeV`).
- Including finite $m_{b,c}$, BMNS Eq. `(5.1)` gives $0.304 \pm 0.108$ GeV, whereas HLP (`1706.08526v2`) obtains heavy-quark-symmetry ambiguities of `180 MeV` ($n_\ell=5$), `215 MeV` ($n_\ell=4$), and `250 MeV` ($n_\ell=3$, matching $\Lambda_{\rm QCD}^{(3)} = 253.4$ MeV). The factor `253/108 = 2.343` (`180/71 = 2.535` massless) arises because BMNS uses the minimal-term Borel ambiguity while HLP equates the ambiguity to the full variation of the renormalon-subtracted matching parameter (consistent with HLP's stated factor `2.5`).

---

## 3. Boosted Event-Shape Factorization, Shape Function, and Soft-Gap Schemes

In `arXiv:2309.00547v2` (`SYM-01`–`SYM-10`, `SYM-18`–`SYM-21`, `SYM-28`), SymPy verifies:
- 2-jettiness threshold $\tau_{2,\min} = 1 - \sqrt{1-4\hat m^2} = 2\hat m^2 + 2\hat m^4 + 4\hat m^6 + O(\hat m^8)$ (Eq. `(2.2)`), matching mJM through $O(\hat m^4)$ with difference $-4\hat m^6 + O(\hat m^8)$ (Eq. `(2.8)`).
- Soft-momentum rescaling: for sJM, $\Delta E$ cancels identically leaving $r_{\tau_s,s} = \sqrt{1-4\hat m^2}$ (Eqs. `(3.51)–(3.52)`); for mJM, $r_{\tau_m,s} = (1+2\hat m^2)\sqrt{1-4\hat m^2} = 1 - 6\hat m^4 - 8\hat m^6 + O(\hat m^8)$ (Eqs. `(3.53)–(3.54)`), matching the vector Born factor $R_0^V$ (Eq. `(A.4)`) and eliminating the $O(\hat m^2)$ sensitivity!
- Exact shape-function map derivative $g'(z) = \frac{256}{3}z^3 e^{-4z}$ (Eq. `(3.13)`), exact basis orthonormality $\langle f_m | f_n \rangle = \delta_{mn}$ ($0\le m,n\le 3$), and **exact rational closed forms for all 10 coefficients of $\hat\Omega_1(\lambda,\Delta,3)$** (Eq. `(3.15)`), e.g.:
  $$c_0^2 = \frac{1}{2},\quad c_0 c_1 = \frac{35\sqrt{3}}{128},\quad c_0 c_2 = \frac{113435\sqrt{5}}{2519424},\quad c_1^2 = \frac{1373147}{2519424},$$
  matching every printed 8-sig-fig entry of Eq. `(3.15)` to `<= 4.65e-9` (`CALC-6` PASS) and independent 35-dps `mpmath` / C++17 Simpson quadrature to `5.17e-13`.
- $b$HQET current anomalous dimension $\gamma_v = \gamma_B + \gamma_S$ has exact zero $n_f\pi^2$ term (Eqs. `(B.8)–(B.9)`).
- Exact Fourier transform of the 1-loop soft function Eq. `(3.10)` yields **$s_{10} = -4\pi^2/3 = -13.1594725$** (proving a **missing minus sign** in PDF Eq. `(B.19)` printing `13.1595`; `CALC-7`). The gap-1/2/3 coefficients $d_1^{(1)} = -(32/3)e^{\gamma_E}L_R = -18.998106\,L_R$, $d_1^{(2)} = -3.936303$, $d_1^{(3)} = -8.356685$ and $\gamma_1^{\rm gap} = d_2 - 2\beta_0^{(5)} d_1$ (`-43.9543, -34.5176, +55.6927`) match Eqs. `(B.20)–(B.24)` using the negative $s_{10}$.
- Exact NLO fixed-order invariance $\tilde A_t + A_t^{\rm ns} = A_t^C$, $\tilde B_p + B_p^{\rm ns} = B_p^C$ for arbitrary profile parameters $(\xi_{A1}, \xi_{B1})$ (Eqs. `(3.60)–(3.61)`, `(3.64)`).

---

## 4. HQET $T$-Meson Calibration Check (`arXiv:2607.24935v2`)

SymPy (`SYM-25`, `SYM-26`) verifies the exact HQET subtraction $m_{B^*}-m_B = 2\lambda_2(m_b)/m_b$ and $\bar\Lambda = m_B - m_b + (\lambda_1+3\lambda_2)/(2m_b)$ (**no $+m_t$**). Our independent refit from Tables 1–3 gives $\lambda_2 = 0.10798 \pm 0.00144\,\mathrm{GeV}^2$, $\bar\Lambda = 0.4728 \pm 0.0639\,\mathrm{GeV}$ (pub `0.473 ± 0.064`), OLS slopes $a_{pp}=0.571224$, $a'_{pp}=0.563336$, $a_{ee}=0.568350$, $a'_{ee}=0.565545$, implying:
- At $m_t^{\rm Pythia} = 172.5$ GeV: $m_t^{\rm pole}(pp) = 172.7294$ GeV ($\Delta = -0.2294$ GeV) and $m_t^{\rm pole}(e^+e^-) = 172.8255$ GeV ($\Delta = -0.3255$ GeV) — **opposite in sign** to the Pearson $\chi^2$ shape fit Eq. `(4.14)` (`+0.320 ± 0.015` GeV, $\chi^2_{\min}/\mathrm{dof}\sim 20\text{–}30$; `CALC-10`).
- Eq. `(4.11)` error combination: linear sum `0.1017` GeV (matching prose `100 MeV`), whereas uncorrelated quadrature yields **`0.0693` GeV** (`CALC-9`).

---

## 5. Separated Calibration vs. Conversion, Conditional $pp$ Scenarios, and `<0.5 GeV` Status

We strictly separate two conceptually distinct steps:
- **Step A — Nonperturbative / MC calibration ($m_t^{\rm MC} \to m_t^{\rm MSR}(1\,\mathrm{GeV})$):** Determined in `2309.00547v2` (Eqs. `(8.1)–(8.6)`, App. D) for $e^+e^- \to t\bar t$ (ISR off, $\Gamma_t=1.4\,\mathrm{GeV}$) boosted 2-jettiness/sJM/mJM with fixed generator, shower, and tune settings (`Pythia 8.305` Monash 2013 `Tune:ee=7`: $+0.03\pm0.21\,\mathrm{GeV}$; `Herwig 7.2.1` default: $+0.12\pm0.25\,\mathrm{GeV}$; `Sherpa 2.2.11` default: $+0.19\pm0.21\,\mathrm{GeV}$), and in **`ATL-PHYS-PUB-2021-034`** (27 July 2021, CDS `2777332`; cited in `2309.00547v2` Ref. `[36]`) for **$pp\to t\bar t$ (`13 TeV`) `POWHEG+PYTHIA 8` (`A14`)** using XCone $R=1.0$ light soft-drop ($z_{\rm cut}=0.01,\beta=2$, $750<p_T<2000\,\mathrm{GeV}$, fit $172.5<m<180\,\mathrm{GeV}$, NLL `1708.02586v2`, `MPI=off` nominal fit): **$\Delta^{\rm MSR} = m_t^{\rm MC} - m_t^{\rm MSR}(1\,\mathrm{GeV}) = 80^{+350}_{-400}\,\mathrm{MeV}$ (Abstract) / `+350/-410 MeV` (Table 1)**.
- **Step B — Certified 4-loop perturbative conversion ($m_t^{\rm MSR}(1\,\mathrm{GeV}) \to \overline{m}_t(\overline{m}_t)$):** Self-consistent 4-loop $R$-evolution with 6→5 flavor matching (`0.0318 GeV`), $\Delta m(1\to\overline{m}_t) \approx 9.76\text{–}9.78\,\mathrm{GeV}$, $R$-scale variation $\lambda\in[0.5,2.0]$ (`0.0474 GeV`), $\alpha_s(M_Z) = 0.1180 \pm 0.0010$ (`0.1012–0.1014 GeV`), and 4-loop $a_4(5,0)$ coefficient uncertainty (`0.0012 GeV`), giving **`0.1118–0.1120 GeV` ($\rho=0$ quadrature)** / **`0.1499–0.1501 GeV` ($\rho=1$ linear)**.

### 5.1 Experimental inputs and why LHC $pp$ translations are strictly conditional

None of the quoted LHC $pp$ measurements matches the `Pythia 8.305` Monash 2013 $e^+e^-$ 2-jettiness setup of `2309.00547v2`:
- **ATLAS+CMS Run 1 combination (`arXiv:2402.08713v2`, `172.52 ± 0.14(stat) ± 0.30(syst) = 172.52 ± 0.33 GeV`):** Combination of **15 measurements** (6 ATLAS + 9 CMS: dilepton, lepton+jets, all-jets at 7 and 8 TeV, plus CMS 8 TeV single-top $t$-channel, $J/\psi$, and secondary vertex; Tables A.2–A.3). ATLAS simulates $t\bar t$ with `POWHEG+PYTHIA6` (alt. `POWHEG+HERWIG6`) and CMS with `MADGRAPH5+PYTHIA6`. The experimental systematic breakdown in Table 2 (e.g., CR `0.04`, UE `0.04`, hadronization `0.02`, QCD rad `0.06`, ME `0.08`, $b$-JES `0.18 GeV`) quantifies sensitivity of the extracted $m_t^{\rm MC}$, not the shift in the MC$\to$MSR calibration map.
- **CMS Run 2 boosted top jet mass (`arXiv:2211.01456v2`, `173.06 ± 0.84 GeV`, $138\,\mathrm{fb}^{-1}$):** Lepton+jets unfolded particle-level **two-step exclusive XCone** jet mass ($R=1.2$, $N_{\rm sub}=3$, $R_{\rm sub}=0.4$, $p_T > 400\,\mathrm{GeV}$), simulated with `POWHEGv2+PYTHIA 8.212` (`CUETP8M2T4`, $\alpha_s^{\rm FSR}(m_Z^2)=0.1365$, 2016) and `8.230` (`CP5`, $\alpha_s^{\rm FSR}(m_Z^2)=0.118$, 2017–2018). Table 1 reports Experimental total `0.61 GeV` (quad `0.607`), Model total `0.47 GeV` (quad `0.4695`), Theory total `0.23 GeV` (uncorr. quad `0.2243`), Stat `0.24 GeV`, Total `0.84 GeV` (quad `0.8387`). **In Table 1, `0.11 GeV` is particle-level FSR** (`0.02 GeV` at model level), **not dipole recoil**; no recoil variation is quoted in `2211.01456v2` Table 1.
- **Light soft-drop target (`arXiv:1708.02586v2` Sec. IV):** Prospective $z_{\rm cut}=0.01, \beta=2, p_T \ge 750\,\mathrm{GeV}$ groomed observable reducing MPI peak shift `4.5 → 1.1 GeV` and residual UE mass uncertainty `~1.4 → ~0.3 GeV` in Pythia 8 studies — directly tested by `ATL-PHYS-PUB-2021-034` at NLL (Sec. 5.4 below).

All LHC $pp$ short-distance scheme numbers in `README.md` Table B and `data/mass_scheme_results.json` are therefore **conditional on the assumed illustrative $e^+e^-$ `Pythia 8.305` offset $\Delta m_{\rm calib} = +0.03\,\mathrm{GeV}$** because no calibration has been validated for a specified $pp$ lepton+jets $Wb$ distribution, generator, parton shower, and tune.

### 5.2 Conditional offset sensitivity across published $e^+e^-$ and ATLAS $pp$ offsets

Evaluating exact 4-loop $R$-evolution + 6→5 matching at $\alpha_s(M_Z)=0.1180$ shows the direct sensitivity to the unvalidated offset (`data/mass_scheme_results.json` `pp_conditional_offset_sensitivity`):

| Assumed offset $\Delta m_{\rm calib}$ | Source | Run 1 (15 meas., `172.52`) $m_t^{\rm MSR}(1)$ / $\overline{m}_t(\overline{m}_t)$ [GeV] | $\Delta\overline{m}_t$ vs `+0.03` [GeV] | CMS Run 2 (`173.06`) $\overline{m}_t(\overline{m}_t)$ [GeV] |
| --- | --- | ---: | ---: | ---: |
| `0.00 GeV` | Zero-offset reference | `172.52` / `162.7280` | `+0.0286` | `163.2423` |
| `+0.03 GeV` | `Pythia 8.305` (`2309.00547v2` Eq. `(8.1)`) | `172.49` / `162.6994` | `0.0000` | `163.2138` |
| `+0.08 GeV` | `POWHEG+PYTHIA 8 A14` (`ATL-PHYS-PUB-2021-034`) | `172.44` / `162.6518` | `-0.0476` | `163.1661` |
| `+0.12 GeV` | `Herwig 7.2.1` (`2309.00547v2` Eq. `(8.3)`) | `172.40` / `162.6137` | `-0.0857` | `163.1280` |
| `+0.18 GeV` | `Pythia 8.205` (`1608.01318v1`, prior) | `172.34` / `162.5565` | `-0.1429` | `163.0709` |
| `+0.19 GeV` | `Sherpa 2.2.11` (`2309.00547v2` Eq. `(8.5)`) | `172.33` / `162.5470` | `-0.1524` | `163.0614` |

The `0.152 GeV` shift between the `Pythia 8.305` and `Sherpa 2.2.11` offsets alone **exceeds** the entire Step B perturbative uncertainty (`0.112 GeV`).

### 5.3 Illustrative $pp$ scenarios, correlation sensitivity, and open status

Using $\sigma(\rho) = \sqrt{(1-\rho)\sum_i s_i^2 + \rho(\sum_i s_i)^2}$ across uniform off-diagonal correlation $\rho\in\{0, 0.5, 1\}$ (with Step A illustrative placeholders separated explicitly from Step B):
- **Pure $e^+e^-$ 2-jettiness calibrations (`2309.00547v2`):** Step A `0.21–0.25 GeV`, Step B `0.112 (0.150) GeV`, combined **`0.238–0.274 GeV` ($\rho=0$) / `0.305–0.343 GeV` ($\rho=0.5$) / `0.360–0.400 GeV` ($\rho=1$)** — **below `0.5 GeV` for $e^+e^-$ 2-jettiness with those specified MC stacks only**.
- **Run 1 15-measurement scenario (and PDG 2024 scenario):** Step A placeholders (`ee=0.21`, `pp_res=0.15`, `CR=0.17`, external ATLAS `2209.00583` dipole-recoil proxy `0.25`, `UE/MPI=0.30`) yield `0.498 / 0.841 / 1.080 GeV`; combined with Step B: **`0.510 / 0.942 / 1.230 GeV`**.
- **CMS Run 2 boosted jet mass scenarios (`2211.01456v2`, separating FSR from recoil):**
  - *Scenario 3a (Table 1 FSR `0.11 GeV`, no recoil proxy):* Step A (`ee=0.21`, `pp_res=0.10`, `CR=0.17`, `FSR=0.11`, `recoil=0.0`, `UE/MPI=0.13`) = `0.335 / 0.561 / 0.720 GeV`; combined = **`0.353 / 0.664 / 0.870 GeV`**.
  - *Scenario 3b (Table 1 FSR `0.11 GeV` + separate `0.25 GeV` external ATLAS `2209.00583` recoil proxy):* Step A = `0.418 / 0.747 / 0.970 GeV`; combined = **`0.4325 / 0.849 / 1.120 GeV`**.
- **Light soft-drop target scenario (`1708.02586v2`):** Step A (`ee=0.21`, `pp_res=0.0`, `CR=0.09`, `recoil=0.10`, `UE/MPI=0.30`) = `0.390 / 0.567 / 0.700 GeV`; combined = **`0.406 / 0.666 / 0.850 GeV`**.

**Conclusion (`<0.5 GeV` status):** *Yes for calibrated $e^+e^-$ 2-jettiness only. For the $pp$ light soft-drop boosted-top NLL calibration (`ATL-PHYS-PUB-2021-034`, Sec. 5.4), Step A+B is `<0.5 GeV` at $\rho=0$ (`+0.3674/-0.4250 GeV`) but exceeds `0.5 GeV` on the negative side at $\rho=1$ (`-0.5598 GeV`). For CMS Run 2 two-step XCone boosted jet mass and all lepton+jets $Wb$ / Run 1 measurements, the `<0.5 GeV` question remains **OPEN***: the `pp_non_ee_residual` entries, the external `0.25 GeV` recoil proxy, and the assumed correlations are **illustrative placeholders**, not derived from selection-specific calibration variations. Closing the $pp$ question requires dedicated selection-specific variations of **parton-shower cutoff $Q_0$**, **hadronization model and tune parameters**, **observable-specific shower recoil scheme**, **color reconnection**, **UE/MPI**, **finite-width `bb4l` off-shell interference**, **generator/tune matching**, and their **inter-source correlation matrix**.

### 5.4 Comparison with the published ATLAS $pp$ light soft-drop calibration (`ATL-PHYS-PUB-2021-034`)

`ATL-PHYS-PUB-2021-034` (27 July 2021, CDS `2777332`; cited in `arXiv:2309.00547v2` Ref. `[36]`, public note & Table 1 at `https://atlas.web.cern.ch/Atlas/GROUPS/PHYSICS/PUBNOTES/ATL-PHYS-PUB-2021-034/`) calibrates `POWHEG+PYTHIA 8` (`A14`, $pp\to t\bar t$ at $13\,\mathrm{TeV}$, $m_t^{\rm MC}=172.5\,\mathrm{GeV}$) using **XCone $R=1.0$ light soft-drop ($z_{\rm cut}=0.01, \beta=2$, $750<p_T<2000\,\mathrm{GeV}$, fit $172.5<m<180\,\mathrm{GeV}$)** against the NLL calculation of `arXiv:1708.02586v2` (`MPI=off` nominal fit in Fig. 9): $m_t^{\rm MSR}(1\,\mathrm{GeV})=172.42\,\mathrm{GeV}$ ($\Omega_{1q}=1.49\,\mathrm{GeV}, x_2=0.52$), giving **$\Delta^{\rm MSR} = 80^{+350}_{-400}\,\mathrm{MeV}$ (Abstract)** and **`+350/-410 MeV` (Table 1)**:

| Source (`ATL-PHYS-PUB-2021-034` Table 1) | Printed [MeV] | Exact quadrature [MeV] |
| --- | ---: | ---: |
| Theory (higher-order NLL scale envelope) | `+230 / -310` | — |
| Fit methodology (fit range, $p_T$ bins) | `±190` | — |
| Underlying Event model (A14 eigentunes, CR) | `±155` | — |
| Total Systematic | **`+340 / -340`** *(typo; see `CALC-14`)* | **`+336.19 / -395.25`** (`+340 / -400`) |
| Statistical Uncertainty | `±100` | — |
| Total Uncertainty | **`+350 / -410`** *(Abstract: `+350 / -400`)* | **`+350.75 / -407.71`** |

Exact 4-loop translation of the nominal ATLAS point ($172.50\to 172.42\,\mathrm{GeV}$): $\overline{m}_t(\overline{m}_t)=162.6327$, $m_t^{\rm PS}(20)=170.7031$, $m_t^{\rm 1S}(30)=171.1200$, $m_t^{\rm pole,4L}=172.4076$ (`172.7116` incl. 5+) GeV (`data/mass_scheme_results.json` `atlas_pp_softdrop_2021_034_calibration`). Adding certified Step B (`0.1118 GeV` $\rho=0$, `0.1498 GeV` $\rho=1$) gives **`+0.3674 / -0.4153 GeV`** (Abstract, $\rho=0$), **`+0.3674 / -0.4250 GeV`** (Table 1, $\rho=0$; exact quad `+0.3681 / -0.4228`), and **`+0.4998 / -0.5598 GeV`** (Table 1, $\rho=1$).

**Direct comparison against our three $pp$ scenarios:**
1. **Light soft-drop scenario (`1708.02586v2`):** Directly matched in observable, $p_T$ range, grooming, and NLL theory. The central offset (`+0.080` vs. `+0.030 GeV`) agrees within `+0.050 GeV` (`Δm̄_t = -0.0476 GeV`), while the published asymmetric uncertainty (`+0.350/-0.410 GeV` Table 1) is dominated by the NLL scale envelope (`+230/-310 MeV`) and pushes the $\rho=1$ negative envelope to `-0.5598 GeV`. Caveats remaining: no `N^2LL` matching, `MPI=off` nominal fit, Fig. 8 relative shifts (incl. `Powheg+Herwig7` and `Recoil-to-coloured off` with `MPI=off`) not folded into Table 1, and no explicit $Q_0$ scan.
2. **CMS Run 2 boosted jet mass (`2211.01456v2`, `173.06 ± 0.84 GeV`):** Does **not** directly apply because CMS uses **two-step exclusive XCone ($R=1.2, N_{\rm sub}=3, R_{\rm sub}=0.4$)** rather than light soft-drop ($R=1.0, z_{\rm cut}=0.01, \beta=2$), selects $p_T>400\,\mathrm{GeV}$ rather than $750\text{–}2000\,\mathrm{GeV}$, uses `PYTHIA 8.212 CUETP8M2T4` / `8.230 CP5` rather than `A14`, and unfolds the full `m_jet` spectrum with UE/MPI included. Replacing `+0.03 GeV` with `+0.08 GeV` shifts conditional $\overline{m}_t(\overline{m}_t)$ by `-0.0477 GeV` (`163.2138 → 163.1661 GeV`); combining `ATL-PHYS-PUB-2021-034` Step A (`+0.350/-0.410`) with CMS Table 1 FSR (`0.11`), illustrative transfer residual (`0.10`), and Step B yields **`+0.3964 / -0.4502 GeV` ($\rho=0$)** and **`+0.7098 / -0.7698 GeV` ($\rho=1$)** — keeping CMS Run 2 **`OPEN`**.
3. **ATLAS+CMS Run 1 15-measurement combination & lepton+jets $Wb$ (`2402.08713v2`, `172.52 ± 0.33 GeV`):** Does **not** apply (boosted groomed single-jet mass at $750\text{–}2000\,\mathrm{GeV}$ with `POWHEG+PYTHIA 8 A14` vs. 15 mostly resolved Run 1 measurements across 6 channels using `POWHEG/MADGRAPH5+PYTHIA6`). **The lepton+jets $Wb$ `<0.5 GeV` question remains unequivocally `OPEN`.**

---

## 6. Forensic Audit of the Legacy 32,768-Row Exploratory Archive

Inspecting `jobs/PC-1993/solve.cpp` and `results_0..3.json` (read-only; not redistributed) reveals a toy rest-frame $b$-jet energy response ($m=172.5$, $W=80.4$, $E_b = 67.513304$ GeV, $\sigma_{E_b} = 0.08 E_b = 5.401064$ GeV, window $|r-m|<25$ GeV corresponding to $y\in[44.3249, 94.3249]$ GeV) with zero QCD mass schemes, $\alpha_s$ running, renormalon, CR, $\Gamma_t$, or shower cutoff $Q_0$:
1. **Jacobian baseline bias:** Expanding $\sqrt{W^2 + 2m(E_b + \delta E)} - m = \delta E - \delta E^2/(2m) + \delta E^3/(2m^2) - \frac{5}{8}\delta E^4/m^3 + O(\delta E^5)$ (`SYM-27`) predicts a leading zero-shift bias $-\sigma_{E_b}^2/(2m) = -0.084555$ GeV (exact truncated-Gaussian integral `-0.084646` GeV, matching C++17 to `1.30e-14` GeV). All 4 tasks match within $|z| \le 1.09$ (`a_mean = -0.084825, -0.084537, -0.084658, -0.084768` GeV; `CALC-11` PASS).
2. **Zero-filling out-of-window events:** $|r-m|\ge 25$ GeV is mapped to `0` instead of excluded.
3. **Unstable ratio column $b/a$:** Because $a < 0$ on all `32,768/32,768` rows, $b/a$ sign-flips on **`4,350` rows** (`2063, 1048, 683, 556` across `t=0..3`) and exceeds $|b/a|>10$ on **`12,890` rows** (ranges `[-16.34, 26.09]` up to `[-11.97, 59.27]`).
4. **Denominator convention:** `delta_se` divides by $N$ instead of $N-1$ (negligible `3.8e-6` relative effect at $N=131{,}072$).
5. **Residual curvature:** After second-order Jacobian subtraction, `quad_resid` means are `-0.000305` to `-0.001134` GeV (`max |res| = 0.011098` GeV).

---

## 7. Genuine PDF-Verified Primary-Source Discrepancies

Every entry below was verified directly in PDF text (`gs -sDEVICE=txtwrite`), NOT from LaTeXML HTML:

| ID | Source & PDF Locator | Finding |
| --- | --- | --- |
| `CALC-7` | `2309.00547v2` Eq. `(B.19)` | Prints `s_{10} = 13.1595` (missing minus sign); exact FT of Eq. `(3.10)` is $-4\pi^2/3 = -13.15947$, used in Eqs. `(B.21)–(B.22)`. |
| `CALC-8` | `2607.24935v2` Eq. `(3.6)` | Prints spurious $+m_t$ in $\bar\Lambda = m_t + m_B - m_b + (\lambda_1 + n\lambda_2(m_b))/(2m_b)$ (reinforced in prose below); numerical `0.473(64)` GeV omits $m_t$. |
| `CALC-9` | `2607.24935v2` Eq. `(4.11)` | Prose says *"uncorrelated"*, yet sums linearly (`0.1017` GeV $\sim$ `100 MeV`) rather than quadrature (`0.0693` GeV). |
| `CALC-10` | `2607.24935v2` Table 3 vs Eq. `(4.14)` | Opposite sign between linear $\langle m_{B\ell}\rangle$ fit (`-0.23 GeV`) and $\chi^2$ shape fit (`+0.320 ± 0.015` GeV, $\chi^2/\mathrm{dof}\sim 20\text{–}30$). |
| `CALC-13` | `2309.00547v2` Sec. 3.2.1 | Prints $\delta m_t^{\rm MSR}(R) = 4\alpha_s^{(5)}(R)/(3\pi)$ (missing factor $R$); Eq. `(3.16)` retains $R$. |
| `CALC-14` | `ATL-PHYS-PUB-2021-034` Table 1 (`tab_01.pdf`) | Prints symmetric `Total Systematic +340/-340 MeV`, whereas exact quadrature of `(+230/-310, ±190, ±155) MeV` yields `+336.19/-395.25 MeV` (`+340/-400`, diff `55.2 MeV`); adding `±100 MeV` stat gives `+350.75/-407.71 MeV` (Table 1 `+350/-410`, Abstract `+350/-400`). |
| `MAN-6` | `2607.24935v2` Eq. `(4.16)` | Denominator prints $1 - m_W^2/m_t + m_b^2/m_t^2$ (missing `^2` on $m_t$ in $m_W^2/m_t^2$). |
| `MAN-7` | `2309.00547v2` Sec. 7 & Sec. 8 | Sec. 7 prints `"200 GeV"` (typo for `"200 MeV"`); Sec. 8 prints `"460 MeV"` directly below Eq. `(8.4)` `0.47 GeV`. |

*Ruled-out LaTeXML artifact:* `2309.00547v2` HTML rendered `171.77 ± 37 GeV`, whereas the PDF prints `(171.77 ± 0.37) GeV` — excluded.
