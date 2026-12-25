# PC-4982 Audit & Corrected 2D London–Abrikosov Vortex MD Study

**Problem:** [PC-4982 — Attainable in-field critical current from mixed vortex pinning in REBCO tapes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4982)  
**Claim:** `partial result` (code/physics audit of the 512-replica `PC-4982` archive plus 177 new datasets / 3,260 independent replicas using exact periodic London–Abrikosov $K_1(r/\lambda)$ repulsion and smooth shifted-force cutoffs).  
**License:** Code under Apache-2.0 (`LICENSE`); text and data under CC BY 4.0.

> **Lineage & scope disclosure.** The archived `solve.cpp` (`sha256: af94f81234a916395d8bdd66b11a7e0496d6cf30611d9e6bee5b8c1976658e7a`, recorded in `submission/data/archive_summary.json`) shares its multi-problem OpenMP wrapper (`fam06`) with `#7383` (`PC-1861`), though `vortex()` (lines 138–168) is a completely separate simulation function. Overdamped 2D point-vortex (London) MD has no superconducting order parameter $\psi$ and no microscopic pair-breaking scale $J_d$, so it **cannot directly compute $J_c / J_d$**; this package resolves the collective vortex-depinning mechanics, archive numerical artifacts, mixed-pinning additivity law, fixed-budget vs fixed-area trade-offs, and field/stiffness/finite-size scaling within the London limit.

---

## 1. Summary of Archive Audit (512 Replicas, `solve.cpp` `vortex()`)

All 4 archive shards (`sh = 0,1,2,3`, 128 replicas each; 512 unique seeds; `transport` length 40; `0` threshold-consistency mismatches) were reproduced identically across 8 cases × 40 drive points (`320` points, `max |v_arch - v_repro| = 4.989 × 10⁻⁷`, matching 6-significant-digit printing) and audited line by line:

| # | Line(s) | Finding | Quantitative Impact |
|---|---------|---------|---------------------|
| **B1** | 154 | **Non-London interaction law + hard cutoff (`r_c = 3`):** uses `r exp(-r) / (r² + 0.001)` instead of exact London–Abrikosov $K_1(r/\lambda)$ ($\lambda = 1$), underestimating vortex repulsion by **$1.638\times$** at $r = 1$, **$2.068\times$** at $r = 2$, and **$2.420\times$** at $r = 3$, with a force jump of $K_1(3) = 0.0402$ (vs $0.000265$ at $r_c = 7.5$, $151.4\times$ smaller). | At $w_b = 0$: switching to $K_1$ at $r_c = 3$ drops $J_c(0.01)$ by **$-16.3\%$** (`sh=0`) and **$-15.6\%$** (`sh=3, A=0.31`); converging to periodic shifted-force $K_1$ ($r_c = 7.5$, validated against $r_c = 5$ and $9$ within $1.9\%$) leaves a net **$-6.8\%$** (`sh=0`) to **$-8.4\%$** (`sh=3`) bias in $J_c(0.01)$ and **$-15.7\%$ to $-16.0\%$** in $J_c(0.001)$. |
| **B2** | 159 | **Force-parameterized pinning & hard `3r_p` cutoff:** `F_p(r) = -f_0 (r/r_p) exp(-r²/2r_p²)` integrates to $U_p(r) = -f_0 r_p \exp(-r^2/2r_p^2)$, so well depth scales as $U_0 = f_0 r_p$ ($0.0475$ large vs $0.0120\text{–}0.0248$ small) while peak force $F_{\mathrm{peak}} = f_0 e^{-1/2}$ is independent of $r_p$ ($0.1516$ large vs $0.0910\text{–}0.1880$ small). Hard cutoff at $3 r_p$ introduces a **$5.49\%$** force step. | Hard `3r_p` shifts `sh=0` $J_c(0.01)$ by $+4.7\%$ (`0.0610` vs `0.0582`). Holding well depth $U_0 = 0.0475$ fixed ($f_S = 0.59375$) instead of $f_0$ lifts mixed (`n_L=200, n_S=300`) $J_c(0.01)$ from `0.0879` to **`0.1422` ($+61.8\%$)**. |
| **B3** | 151 | **Global sinusoidal washboard `-0.08 sin(4πx/L)` (refuted naive intuition!):** despite amplitude `0.08` exceeding $J_c(0.01)$ itself, wavelength $\lambda_{\mathrm{wb}} = L/2 = 5$ spans 5 vortex spacings, so collective phase cancellation makes $\sum_i \sin(4\pi x_i/L) \approx 0$. | **Pure washboard slides freely:** $\max|v - F_d| = 1.80 \times 10^{-4}$ (archive) and $7.22 \times 10^{-5}$ (RK4). **With random pins (`A=0.23`),** adding `wb=0.08` shifts $J_c(0.01)$ by at most **$1.9\%$** across `sh=0..3` — the archive `onset ≈ 0.076` actually originates from the random large pins ($J_c(0.01) \approx 0.063$) rounded by the coarse `0.02` drive step. By contrast, two localized Gaussian twin planes ($r_{\mathrm{tw}} = 0.19$) increase `sh=0` $J_c(0.01)$ by $+5.0\%$ ($F_{\mathrm{peak}}=0.08$) and $+8.9\%$ ($0.1516$). |
| **B4** | 148, 162 | **Short transient (`steps=1000`, $t=30$), coarse `Δf=0.02`, square init, no wrapping:** at $v = 0.001$ a vortex travels only $0.015$ spacing during the measurement window ($k \ge 500$). | Archive `steps=1000` underestimates `sh=0` $J_c(0.001)$ by **$1.91\times$** (`0.0232` $\to$ `0.0443` at `steps=6000`). At `v_c = 0.01`, `st2k/st4k/st8k`, `rk4_dt01`, `eul_dt03`, and `eul_dt015` all agree within $2.5\%\text{–}2.9\%$. Square init ($\langle|\psi_6|\rangle = 0.114$), annealed near-triangular ($0.514$), random+anneal ($0.500$), and commensurate triangular box ($0.512$) all agree within $3.4\%$. |

Also note **defect area fraction:** `n_L = 200` pins of $r_L = 0.19$ in $L^2 = 100$ already cover $\phi_L = 0.2268$ (Poisson non-overlapping $0.2029$); adding `300` small pins ($r_S = 0.08$) raises total $\phi = 0.2871$ ($0.2496$ non-overlapping), already in the regime where core overlap and $T_c$ suppression matter in real REBCO tapes.

![Audit Ablation](figures/fig1_audit_ablation.svg)

---

## 2. Repaired Solver Verification (`submission/vortex_fixed.cpp`)

- Exact periodic-image sum of London–Abrikosov $K_1(r/\lambda)/\lambda$ with cubic Hermite lookup table (`K1_rel = 1.47 × 10⁻¹⁰`, `K0_rel = 1.43 × 10⁻¹⁰` vs `std::cyl_bessel_k`).
- Shifted-force $C^0$ continuous cutoffs ($r_c = 7.5\lambda$ for vortices, $5 r_p$ for pins); symmetric pair loop enforcing Newton's 3rd law to **`5.39 × 10⁻¹⁵`** and central finite-difference $-\nabla U = \mathbf{F}$ to **`4.24 × 10⁻⁸`**.
- Adaptive-substepped RK2/RK4 integration with wrapping into $[0, L)$; across all 177 datasets (3,260 replicas): **`neg = 0`**, **`min r_min_prod = 0.4564`** (zero vortex overlaps), and clean unpinned Abrikosov cage stiffness $k_{\mathrm{eff}}(B, \lambda)$ directly measured to evaluate the Labusch parameter $\kappa_L = f_0 / (r_p k_{\mathrm{eff}})$. At $B = 1.0, \lambda = 1.0$, $k_{\mathrm{eff}} = 2.3859$, so large pins have $\kappa_L = 0.551$ while small pins cross the Labusch threshold $\kappa_L = 1$ inside the archive sweep ($\kappa_L = 0.786$ at $A=0.15$ to $1.624$ at $A=0.31$).

---

## 3. Core Physics Findings (No Washboard, Exact Periodic $K_1$)

### 3.1 Universal Quadrature-Sum Law (Not Linear Additivity)
Across all **20** matched `(n_S, A)` Gaussian pairs ($n_L = 200$, $n_S \in \{100,200,300,500,800\}$, $A \in \{0.15,0.23,0.31,0.45\}$), mixed pinning obeys a random-force **quadrature-sum law** rather than linear addition:
- $v_c = 0.01$: $J_c(L+S) / \sqrt{J_c(L)^2 + J_c(S)^2} \in [0.9829, 1.0640]$ (mean **`1.0285`**), whereas $J_c(L+S) / [J_c(L)+J_c(S)] \in [0.6953, 0.8276]$ (mean **`0.7549`**).
- $v_c = 0.003$: $M/\mathrm{Quad}$ rises to mean **`1.1017`** (`[1.0694, 1.1679]`), reflecting mild cooperative sharpening of the $V$–$I$ onset.
- The same law holds for **fixed well depth $U_0 = 0.0475$** (`1.0159`, `0.9968`), **Lorentzian core pinning** (`1.0274`, `1.0136`), and **all $\lambda \in \{0.5, 0.75, 1.5, 2.0\}$** (`1.0677`, `1.0434`, `1.0392`, `1.0550`).

![Quadrature Law](figures/fig2_quadrature_law.svg)

### 3.2 Budget Inversion & Collective Power-Law Scaling
- **Fixed peak-force / pin-count budget** ($N = 400$, $f_0 = 0.25$): **large pins win** (`0.0814` pure large vs `0.0527` pure small; $1.546\times$) because larger $r_p$ provides $2.375\times$ deeper wells and $5.64\times$ capture area.
- **Fixed defect area fraction** ($\phi = 0.2268$, equivalent to 200 large pins, where 1 large pin trades for $5.64$ small pins): **small pins win**, jumping from `0.0596` (`L200`) to **`0.0879` ($1.473\times$)** at fixed $F_{\mathrm{peak}}$ and **`0.2322` ($3.894\times$)** at 75% replacement with fixed $U_0 = 0.0475$.
- **Density scaling** $J_c \propto n_p^\alpha$: large-only ($n_L = 50\text{–}1000$) gives **$\alpha = 0.4630$** ($R^2 = 0.99885$); small-only ($n_S = 100\text{–}800$) gives $\alpha = 0.4227\text{–}0.4785$ ($R^2 \ge 0.9974$). Because doubling $J_c$ requires $\sim 4.5\times$ higher uncorrelated defect density, random point defects rapidly consume superconducting area fraction $\phi$.
- **Strength scaling** $J_c \propto A^\gamma$ ($A = 0.15\text{–}0.45$): $\gamma = 1.155\text{–}1.225$ ($R^2 \ge 0.9972$).

![Budgets and Scaling](figures/fig3_budgets_and_scaling.svg)

### 3.3 Magnetic-Field Sweep, Stiffness Sweep, Hysteresis, & Finite-Size Convergence
- **Field sweep ($B = n/L^2 = 0.25\text{–}2.56$, $\lambda = 1$):** $J_c(B) \propto B^{-\beta}$ yields $\beta = 0.5672$ ($R^2 = 0.9866$) for `L200`, $0.5274$ ($0.9949$) for `mix A=0.23`, and $0.5134$ ($0.9980$) for `mix A=0.31`. Consequently, the relative boost $J_c(\mathrm{mix}, A=0.31) / J_c(L200)$ **increases at high fields** from **`1.476×`** at $B = 0.25$ (where $J_c = 0.1762$ reaches **`93.7%`** of $F_{\mathrm{peak},S} = 0.1880$) to **`1.673×`** at $B = 2.56$ (`0.0518` vs `0.0310`), as small defects suppress the high-field ordering into a triangular lattice ($\langle|\psi_6|\rangle$: `0.896 -> 0.727`).
- **Stiffness sweep ($\lambda = 0.5\text{–}2.0$, $k_{\mathrm{eff}} = 1.48\text{–}2.83$):** $J_c \propto k_{\mathrm{eff}}^{-\delta}$ with $\delta = 0.213$ (`L200`), $0.324$ (`S300`), $0.300$ (`mix`).
- **Hysteresis & protocol:** up- vs down-ramp agrees within $2.0\%$ at $v_c = 0.01$ (`sh=0`: `0.0582` vs `0.0593`; `sh=3`: `0.0878` vs `0.0860`); independent quench from $d=0$ differs by $-4.7\%$ (`sh=3`: `0.0837`).
- **Finite-size convergence ($L = 10, 14, 20$):** `sh=0` gives `0.0596 / 0.0600 / 0.0588` (rel. spread `2.1%`); `sh=3, A=0.23` gives `0.0756 / 0.0751 / 0.0744` (rel. spread `1.6%`).

![Field and Finite-Size Scaling](figures/fig4_field_and_fss.svg)

---

## 4. Verification & Reproducibility

Run the pure Python 3 stdlib verifier (zero external packages, deterministic, byte-identical output across repeated runs):

```bash
bash submission/verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 submission/tamper_test.py
```

- `submission/verify.sh`: **32/32 checks PASS**, byte-identical ×2 (saved in `check_output.txt`).
- `submission/tamper_test.py`: **9/9 tamper cases rejected** (`code_sha256_mismatch`, `archive_threshold_mismatch`, `archive_parity_violation`, `newton_3rd_law_violation`, `unpinned_neg_nonzero`, `r_min_prod_violation`, `quadrature_law_broken`, `finite_size_broken`, `washboard_cancellation_broken`).
- Compiling `submission/vortex_fixed.cpp`: `g++ -O3 -march=znver3 -std=c++17 -fopenmp submission/vortex_fixed.cpp -o vortex_fixed`; full 177-task parameter list is in `submission/campaign_tasks.tsv`.

---

## 5. Sources Verified & Used

- A. I. Larkin and Yu. N. Ovchinnikov, *J. Low Temp. Phys.* **34**, 409–428 (1979), DOI: `10.1007/BF00117160`.
- G. Blatter, M. V. Feigel'man, V. B. Geshkenbein, A. I. Larkin, and V. M. Vinokur, *Rev. Mod. Phys.* **66**, 1125–1388 (1994), DOI: `10.1103/RevModPhys.66.1125`.
- G. Blatter, V. B. Geshkenbein, and J. A. G. Koopmann, *Phys. Rev. Lett.* **92**, 067009 (2004), DOI: `10.1103/PhysRevLett.92.067009`.
- A. E. Koshelev and A. B. Kolton, *Phys. Rev. B* **84**, 104528 (2011), DOI: `10.1103/PhysRevB.84.104528`.
- R. Willa, V. B. Geshkenbein, R. Prozorov, and G. Blatter, *Phys. Rev. Lett.* **115**, 207001 (2015), DOI: `10.1103/PhysRevLett.115.207001`.
- R. Willa, V. B. Geshkenbein, and G. Blatter, *Phys. Rev. B* **93**, 064515 (2016), DOI: `10.1103/PhysRevB.93.064515`.
- I. A. Sadovskyy, A. E. Koshelev, A. Glatz, V. Ortalan, M. W. Rupich, and M. Leroux, *Phys. Rev. Applied* **5**, 014011 (2016), DOI: `10.1103/PhysRevApplied.5.014011`.
- W.-K. Kwok, U. Welp, A. Glatz, A. E. Koshelev, K. J. Kihlstrom, and G. W. Crabtree, *Rep. Prog. Phys.* **79**, 116501 (2016), DOI: `10.1088/0034-4885/79/11/116501`.
- C. Reichhardt and C. J. Olson Reichhardt, *Rep. Prog. Phys.* **80**, 026501 (2017), DOI: `10.1088/1361-6633/80/2/026501`.
- S. Eley, M. Miura, B. Maiorov, and L. Civale, *Nature Materials* **16**, 409–413 (2017), DOI: `10.1038/nmat4840`.
- M. Buchacek, R. Willa, V. B. Geshkenbein, and G. Blatter, *Phys. Rev. B* **98**, 094510 (2018), DOI: `10.1103/PhysRevB.98.094510`.
- T. Matsushita and M. Kiuchi, *Appl. Phys. Express* **12**, 023004 (2019), DOI: `10.7567/1882-0786/aaf787`.
- I. A. Sadovskyy, A. E. Koshelev, W.-K. Kwok, U. Welp, and A. Glatz, *Proc. Natl. Acad. Sci. U.S.A.* **116**, 10291–10296 (2019), DOI: `10.1073/pnas.1817417116` (`arXiv:1904.11120`).
- M. Buchacek, R. Willa, V. B. Geshkenbein, and G. Blatter, *Phys. Rev. B* **100**, 014501 (2019), DOI: `10.1103/PhysRevB.100.014501`.
- C. W. W. Haddon and D. P. Hampshire, *IEEE Trans. Appl. Supercond.* **33**, 8000505 (2023), DOI: `10.1109/TASC.2023.3253065`.
- A. Soman, S. C. Wimbush, N. J. Long, M. W. Rupich, J. Leveneur, and J. Kennedy, *Supercond. Sci. Technol.* **37**, 085004 (2024), DOI: `10.1088/1361-6668/ad57fa`.
- Y. Li, N. Liu, Z. Guo, L. Chen, D. Gong, D. Wang, and Y. Ma, *Materials* **19**, 300 (2026), DOI: `10.3390/ma19020300`.
- A. Goyal, R. Kumar, A. Galluzzi, and M. Polichetti, *Materials* **19**, 745 (2026), DOI: `10.3390/ma19040745`.
