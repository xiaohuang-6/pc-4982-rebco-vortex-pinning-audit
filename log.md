# PC-4982 Audit & Repair Log

Chronological summary of the audit, bug fixes, simulation campaign, and verification (timestamps UTC, 2026-12-25).

1. **Duplicate check & archive inspection (09:40–09:42):**
   - Verified no open/accepted `PC-4982` solution submission exists on `OpenRSI-Foundation/physics-commons`.
   - Read `problem.json`, `README.md`, `solve.cpp` (`vortex()` lines 138–168), and all 4 `results_0..3.json` shards (512 replicas, 512 unique seeds, 40 drive points each, `0` threshold mismatches).
   - Identified `fam06` wrapper lineage shared with `#7383` (`PC-1861`), noting `vortex()` is an independent function.

2. **Line-by-line audit & parity check (09:42–09:55):**
   - Audited interaction law `r exp(-r)/(r^2+0.001)` vs exact London–Abrikosov $K_1(r/\lambda)$ ($1.638\times$ at $r=1$, $2.068\times$ at $r=2$, $2.420\times$ at $r=3$), Gaussian pinning potential $U_p = -f_0 r_p \exp(-r^2/2r_p^2)$ with $5.49\%$ hard-cutoff step at $3r_p$, sinusoidal washboard `-0.08 sin(4*pi*x/L)`, short `steps=1000` transient, Euler `dt=0.03`, coarse `Δf=0.02`, square init, and un-wrapped positions.
   - Built `vortex_fixed.cpp` (`K_1/K_0` cubic Hermite lookup table accurate to `1.47e-10` / `1.43e-10`, periodic image sum with shifted-force $C^0$ cutoff, symmetric pair loop with Newton's 3rd law error `5.39e-15`, central finite-difference $-\nabla U = \mathbf{F}$ error `4.24e-8`, adaptive substepping, hexatic order $\langle|\psi_6|\rangle$, and clean-lattice cage stiffness $k_{\mathrm{eff}}$).
   - Verified exact 40-point reproduction of `solve.cpp` `vortex()` across all 4 shards (`sh=0,1,2,3`, `idx=0,1`; 320 points, `max |v_arch - v_repro| = 4.989e-7`, matching 6-significant-digit output rounding).

3. **Three-part HPC production campaign (09:55–10:50):**
   - Split 177 tasks (3,260 independent replicas) into three balanced 128-core CPU `debug` runs (all `0` failures, `0` stderr, `neg = 0`, `min r_min_prod = 0.4564`):
     - `pc4982-p1` (Slurm `63878189`, 94/94 tasks, `1297.4 s`): archive reproduction, pure-washboard analytic checks, step/integrator convergence, interaction-law & cutoff ablations, pin-cutoff ablation, washboard vs localized twin-plane comparison, initial-condition & commensurate-box checks, hysteresis, independent quench, clean $k_{\mathrm{eff}}(B, \lambda)$, and core mixed `(n_S, A)` grid.
     - `pc4982-p2` (Slurm `63878670`, 42/42 tasks, `867.6 s`): matched small-only grid, large-only density sweep (`n_L = 50..1000`), fixed peak-force budget, fixed well-depth $U_0 = 0.0475$ series, and Lorentzian core-pinning checks.
     - `pc4982-p3` (Slurm `63878981`, 41/41 tasks, `833.9 s`): fixed defect area ($\phi = 0.2268$) series at fixed $F_{\mathrm{peak}}$ and fixed $U_0$, magnetic-field sweep ($B = 0.25\text{–}2.56$), penetration-depth sweep ($\lambda = 0.5\text{–}2.0$), and finite-size scaling ($L = 10, 14, 20$).
   - Key surprise resolved by control run: pure washboard (`g1_wb_only_arch` / `g1_wb_only_exact`) exhibits near-exact free flux flow ($\max|v - F_d| \le 1.80\times 10^{-4}$) due to collective phase cancellation across the $\lambda_{\mathrm{wb}} = L/2$ sinusoid; with random pins (`A=0.23`), `wb=0.08` changes $J_c(0.01)$ by at most $1.9\%$.

4. **Packaging, literature check & verification (10:50–10:55):**
   - Verified every citation via Crossref API (`18` verified DOIs, zero unverified references).
   - Generated 4 pure-Python SVG vector figures (`figures/fig1..fig4.svg`), packed all 177 datasets deterministically (`submission/data/campaign_summary.json.gz`, `179.2 KB`) and 512-replica archive summary (`archive_summary.json`, `10.1 KB`), recorded SHA-256 manifest.
   - Ran `submission/verify.sh` twice under `PYTHONDONTWRITEBYTECODE=1`: **32/32 PASS**, byte-identical output saved to `check_output.txt`.
   - Ran `submission/tamper_test.py`: **9/9 tamper cases rejected**.

5. **Revision 1 — addressing intake review (`pc-intake:revision-1`, 19:45–19:51):**
   - Reframed "universal quadrature-sum law" as an approximate, $v_c$-dependent quadrature combination rule in the issue title/body, `README.md`, `figures/fig2_quadrature_law.svg` (`figures/make_figs.py`), and `submission/verify.py`.
   - Opened and verified Matsushita and Kiuchi (2018), *Prog. Supercond. Cryog.* **20**(1), 1–10, DOI `10.9714/psac.2018.20.1.001` (PDF via KoreaScience), confirming Eq. (1) $F_{\mathrm{p}} = (F_{\mathrm{np}}^2 + F_{\mathrm{ap}}^2)^{1/2}$ and Eq. (9) $J_c = (J_{\mathrm{nc}}^2 + J_{\mathrm{ac}}^2)^{1/2}$, and added it to `README.md` and `#7506`.
   - Propagated combined standard errors for all 20 Gaussian pairs (plus fixed-$U_0$, Lorentzian, and $\lambda$ controls) at $v_c = 0.01$ (mean `1.0285 ± 0.0046`, `12/20` above `1` by `> 2` SE, $\chi^2 = 126.3$), $v_c = 0.003$ (mean `1.1017 ± 0.0063`, range `[1.0694, 1.1679]`, `20/20` above `1` by `> 2` SE, $\chi^2 = 292.6$), and $v_c = 0.001$ (mean `1.0793 ± 0.0108`, `6/20` above `1` by `> 2` SE, $\chi^2 = 70.2$).
   - Corrected the Labusch calculation in `README.md` Section 2 and `submission/verify.py`: replaced the stabilising centre slope $f_0/r_p$ with the exact Gaussian maximum destabilising slope $\max[-U_p''(r)] = 2 e^{-3/2} f_0/r_p \approx 0.446260\, f_0/r_p$ at $r = \sqrt{3}\, r_p$. At $B=1.0, \lambda=1.0$ ($k_{\mathrm{eff}} = 2.3859 \pm 0.0407$), large pins give $\kappa_L = 0.246$ and all archive small pins (`A = 0.15–0.31`) remain subcritical ($\kappa_L = 0.351\text{–}0.725 < 1$), crossing `1` only outside the archive sweep (`A = 0.45`: `1.052`; fixed-$U_0$: `1.388`).
   - Added the audited `solve.cpp` and `results_0..3.json` byte-for-byte under `submission/archive/`, pinned all 8 hashes in `submission/data/sha256_manifest.json`, and updated `submission/verify.py` to audit `results_0..3.json` directly (512 replicas, 512 unique seeds, 0 threshold mismatches, `min_velocity`, shard onset means, and parity metadata match). Verified directly that compiling `submission/archive/solve.cpp` with `g++ -O3 -march=znver3 -std=c++17 -fopenmp -DREPS=2` reproduces shard 0 (`idx=0,1`) with `max |v_arch - v_repro| = 0.000e+00`.
   - Verified `submission/verify.sh` twice under `PYTHONDONTWRITEBYTECODE=1`: **40/40 PASS**, byte-identical (`check_output.txt`), and `submission/tamper_test.py`: **13/13 rejected** (including 4 new tampers for `archive/solve.cpp`, raw `archive/results_0.json` onset mismatch, `v_c = 0.003` quadrature z-score collapse, and Labusch `k_eff` shift).
