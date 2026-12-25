#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

// Exact precomputed lookup table for K_1(r) / r on [r_min, r_max] using log-spacing
// and cubic Hermite interpolation, verified against std::cyl_bessel_k(1, r) and K_0(r).
struct K1Table {
  double rmin = 0.01;
  double rmax = 12.0;
  int N = 4096;
  double lmin, dl, inv_dl;
  vector<double> f, df; // f(u) = K1(r) where u = ln(r), df = dK1/du = -r K0(r) - K1(r)
  vector<double> k0;    // K0(r) for potential energy

  void init() {
    lmin = log(rmin);
    dl = (log(rmax) - lmin) / (N - 1);
    inv_dl = 1.0 / dl;
    f.resize(N);
    df.resize(N);
    k0.resize(N);
    for (int i = 0; i < N; i++) {
      double r = exp(lmin + i * dl);
      double v0 = cyl_bessel_k(0, r);
      double v1 = cyl_bessel_k(1, r);
      k0[i] = v0;
      f[i] = v1;
      df[i] = -r * v0 - v1; // dK1/dr = -K0(r) - K1(r)/r
    }
  }

  inline double eval_k1(double r) const {
    if (r >= rmax) return cyl_bessel_k(1, r);
    if (r <= rmin) return cyl_bessel_k(1, r);
    double u = (log(r) - lmin) * inv_dl;
    int i = (int)u;
    if (i < 0) i = 0;
    if (i >= N - 1) i = N - 2;
    double t = u - i;
    double t2 = t * t, t3 = t2 * t;
    double h00 = 2 * t3 - 3 * t2 + 1;
    double h10 = t3 - 2 * t2 + t;
    double h01 = -2 * t3 + 3 * t2;
    double h11 = t3 - t2;
    return h00 * f[i] + h10 * dl * df[i] + h01 * f[i + 1] + h11 * dl * df[i + 1];
  }

  inline double eval_k0(double r) const {
    if (r >= rmax || r <= rmin) return cyl_bessel_k(0, r);
    // Cubic Hermite using dK0/du = -r K1(r)
    double u = (log(r) - lmin) * inv_dl;
    int i = (int)u;
    if (i < 0) i = 0;
    if (i >= N - 1) i = N - 2;
    double t = u - i;
    double t2 = t * t, t3 = t2 * t;
    double r0 = exp(lmin + i * dl);
    double r1 = exp(lmin + (i + 1) * dl);
    double d0 = -r0 * f[i];
    double d1 = -r1 * f[i + 1];
    double h00 = 2 * t3 - 3 * t2 + 1;
    double h10 = t3 - 2 * t2 + t;
    double h01 = -2 * t3 + 3 * t2;
    double h11 = t3 - t2;
    return h00 * k0[i] + h10 * dl * d0 + h01 * k0[i + 1] + h11 * dl * d1;
  }
};

static K1Table g_k1;

struct Config {
  string tag = "test";
  string out = "out.json";
  int n = 100;           // number of vortices
  double Lx = 10.0;      // box size x
  double Ly = 10.0;      // box size y
  int n_large = 200;     // number of large pins
  int n_small = 0;       // number of small pins
  double r_large = 0.19;
  double f_large = 0.25; // f0 parameter (peak force = f0*exp(-0.5))
  double r_small = 0.08;
  double f_small = 0.23; // A parameter (or fixed U0/r_small if pin_mode==1)
  int pin_mode = 0;      // 0: Gauss force-param (archive), 1: Gauss fixed-U0 (f0=f_small/r_small for small, f_large/r_large for large? No, pass f0 directly), 2: Lorentzian core U=-U0/(1+r^2/(2r_p^2))
  double pin_cut_mult = 5.0; // cutoff = pin_cut_mult * r_p
  int pin_shift = 1;     // 1: shifted-force cutoff (continuous force), 0: hard cutoff
  int vv_mode = 1;       // 0: archive exp(-r)/(r^2+0.001), 1: exact K1(r/lambda)/lambda
  double lam = 1.0;      // penetration depth lambda
  double vv_rcut = 7.5;  // vortex-vortex cutoff (in absolute units; max allowed L/2 for min-image or periodic sum)
  int vv_periodic = 1;   // 0: minimum image only, 1: exact periodic image sum over m_x,m_y in {-S..S}
  int vv_shift = 1;      // 1: shifted-force K1(r) - K1(rcut), 0: hard cutoff
  int wb_mode = 0;       // 0: none, 1: archive -wb_amp*sin(4*pi*x/Lx), 2: 2 localized Gaussian twin planes at Lx/4, 3Lx/4
  double wb_amp = 0.08;
  double tw_r = 0.19;
  int integrator = 1;    // 0: Euler, 1: RK2 (Heun), 2: RK4
  double dt = 0.02;
  int init_mode = 1;     // 0: archive perturbed square, 1: triangular-like + thermal anneal, 2: random + anneal, 3: pure square (no anneal)
  int anneal_steps = 1500;
  double anneal_T0 = 0.5;
  int sweep_mode = 0;    // 0: up-ramp, 1: down-ramp (start at d_max), 2: independent from drive=0 state, 3: up then down (hysteresis)
  double d_start = 0.0;
  double d_step = 0.01;
  int d_count = 35;
  int steps = 4000;      // steps per drive value
  double meas_frac = 0.5;// final fraction averaged
  double vc1 = 0.01, vc2 = 0.003, vc3 = 0.001;
  int reps = 16;
  int seed_base = 0;     // 0: use archive seed formula 498200+idx for pins, 1: custom offset
  int pin_seed_offset = 498200;
  int arch_idx_mode = 0; // if 1: use exact archive RNG seeding for replica i (requires sh in arch_sh)
  int arch_sh = 0;
  int arch_A_from_idx = 0;
  int save_trace = 1;    // 1: save mean trace + per-rep jc; 2: save all per-rep traces
  int do_cage_k = 0;     // 1: measure effective cage stiffness at zero drive
  int check_energy = 0;  // 1: verify -grad U == F and Newton's 3rd law at start
  int full_vv_scale = 1; // 1: standard f_vv pref = 1.0
  double vv_pref = 1.0;
  int exact_k1_check = 0;// 1: compare table vs std::cyl_bessel_k
  int meas_psi6 = 1;     // 1: compute hexatic order <|psi_6|> at d=0 and at d_last
  int max_substeps = 16; // adaptive substepping cap if max|F|*dt > step_lim
  double step_lim = 0.05;// max vortex displacement per substep (0 disables)
};

struct Pin {
  double x, y, r, f0, rc, rc2, f_at_rc;
  int is_small;
};

struct Sim {
  const Config& cfg;
  int n;
  double Lx, Ly, invLx, invLy;
  int mx_max, my_max;
  vector<Pin> pins;
  // Spatial cell list for pins (if large L)
  double vv_rc, vv_rc2, vv_f_at_rc;
  int use_cell = 0;

  Sim(const Config& c) : cfg(c), n(c.n), Lx(c.Lx), Ly(c.Ly), invLx(1.0 / c.Lx), invLy(1.0 / c.Ly) {
    vv_rc = cfg.vv_rcut;
    vv_rc2 = vv_rc * vv_rc;
    if (cfg.vv_periodic) {
      mx_max = (int)ceil((vv_rc + 0.5 * Lx) / Lx);
      my_max = (int)ceil((vv_rc + 0.5 * Ly) / Ly);
      // With min-image dx in [-Lx/2, Lx/2], max |dx + m*Lx| <= |dx| + |m|*Lx,
      // need (m+0.5)*Lx >= vv_rc => m >= vv_rc/Lx - 0.5
      mx_max = max(0, (int)ceil(vv_rc / Lx - 0.5));
      my_max = max(0, (int)ceil(vv_rc / Ly - 0.5));
    } else {
      mx_max = 0;
      my_max = 0;
    }
    if (cfg.vv_mode == 1 && cfg.vv_shift) {
      vv_f_at_rc = cfg.vv_pref * g_k1.eval_k1(vv_rc / cfg.lam) / cfg.lam;
    } else {
      vv_f_at_rc = 0.0;
    }
  }

  inline double wrapx(double z) const { return z - Lx * nearbyint(z * invLx); }
  inline double wrapy(double z) const { return z - Ly * nearbyint(z * invLy); }
  inline double modx(double z) const { z -= Lx * floor(z * invLx); return z >= Lx ? z - Lx : z; }
  inline double mody(double z) const { z -= Ly * floor(z * invLy); return z >= Ly ? z - Ly : z; }

  inline void add_vv_pair(double dx, double dy, double& fx, double& fy, double& rmin2, double* U_out = nullptr) const {
    double r2 = dx * dx + dy * dy;
    if (r2 >= vv_rc2 || r2 < 1e-24) return;
    if (r2 < rmin2) rmin2 = r2;
    if (cfg.vv_mode == 0) {
      double r = sqrt(r2);
      double w = cfg.vv_pref * exp(-r) / (r2 + 0.001);
      fx += dx * w;
      fy += dy * w;
      if (U_out) {
        // Approximate potential not exact for softened Yukawa-like force; skip
      }
    } else {
      double r = sqrt(r2);
      double inv_r = 1.0 / r;
      double k1 = cfg.vv_pref * g_k1.eval_k1(r / cfg.lam) / cfg.lam;
      double fmag = k1 - vv_f_at_rc;
      double w = fmag * inv_r;
      fx += dx * w;
      fy += dy * w;
      if (U_out) {
        double u = cfg.vv_pref * (g_k1.eval_k0(r / cfg.lam) - g_k1.eval_k0(vv_rc / cfg.lam));
        if (cfg.vv_shift) u += (r - vv_rc) * vv_f_at_rc;
        *U_out += u;
      }
    }
  }

  inline void pin_force_eval(const Pin& p, double dx, double dy, double& fx, double& fy, double* U_out = nullptr) const {
    double r2 = dx * dx + dy * dy;
    if (r2 >= p.rc2) return;
    double r = p.r;
    double inv_r = 1.0 / r;
    if (cfg.pin_mode == 0 || cfg.pin_mode == 1) {
      // Gaussian: U = -f0 * r * exp(-r2/(2r^2)), F = -f0 * (d/r) * exp(-r2/(2r^2))
      double s = exp(-0.5 * r2 * inv_r * inv_r);
      double w = p.f0 * s * inv_r;
      if (cfg.pin_shift && r2 > 1e-24) {
        double dist = sqrt(r2);
        w -= p.f_at_rc / dist;
      }
      fx -= dx * w;
      fy -= dy * w;
      if (U_out) {
        double u = -p.f0 * r * (s - exp(-0.5 * cfg.pin_cut_mult * cfg.pin_cut_mult));
        if (cfg.pin_shift) u -= (sqrt(r2) - p.rc) * p.f_at_rc;
        *U_out += u;
      }
    } else {
      // Lorentzian core: U = -U0 / (1 + r2/(2r^2)), with U0 = f0 * r
      // -dU/dr = -U0 * (r_d / r^2) / (1 + r2/(2r^2))^2
      double U0 = p.f0 * r;
      double q = 1.0 + 0.5 * r2 * inv_r * inv_r;
      double w = U0 * inv_r * inv_r / (q * q);
      if (cfg.pin_shift && r2 > 1e-24) {
        double dist = sqrt(r2);
        w -= p.f_at_rc / dist;
      }
      fx -= dx * w;
      fy -= dy * w;
      if (U_out) {
        double qc = 1.0 + 0.5 * cfg.pin_cut_mult * cfg.pin_cut_mult;
        double u = -U0 * (1.0 / q - 1.0 / qc);
        if (cfg.pin_shift) u -= (sqrt(r2) - p.rc) * p.f_at_rc;
        *U_out += u;
      }
    }
  }

  inline double wb_force(double x) const {
    if (cfg.wb_mode == 0) return 0.0;
    if (cfg.wb_mode == 1) return -cfg.wb_amp * sin(4.0 * M_PI * x * invLx);
    // Two localized Gaussian twin planes at x = 0.25*Lx and 0.75*Lx, with peak force = wb_amp
    double f = 0.0;
    double r = cfg.tw_r;
    double f0 = cfg.wb_amp * exp(0.5);
    double rc = cfg.pin_cut_mult * r;
    for (double xtw : {0.25 * Lx, 0.75 * Lx}) {
      double dx = wrapx(x - xtw);
      if (fabs(dx) < rc) {
        f -= f0 * (dx / r) * exp(-0.5 * (dx * dx) / (r * r));
      }
    }
    return f;
  }

  inline double wb_pot(double x) const {
    if (cfg.wb_mode == 0) return 0.0;
    if (cfg.wb_mode == 1) return -cfg.wb_amp * (Lx / (4.0 * M_PI)) * cos(4.0 * M_PI * x * invLx);
    double u = 0.0;
    double r = cfg.tw_r;
    double f0 = cfg.wb_amp * exp(0.5);
    double rc = cfg.pin_cut_mult * r;
    for (double xtw : {0.25 * Lx, 0.75 * Lx}) {
      double dx = wrapx(x - xtw);
      if (fabs(dx) < rc) {
        u -= f0 * r * exp(-0.5 * (dx * dx) / (r * r));
      }
    }
    return u;
  }

  void build_pins(int idx, double f_small_use, double f_large_use) {
    pins.clear();
    mt19937_64 base(cfg.pin_seed_offset + idx);
    auto u01 = [&]() { return generate_canonical<double, 53>(base); };
    int total = cfg.n_large + cfg.n_small;
    pins.reserve(total);
    for (int t = 0; t < total; t++) {
      Pin p;
      p.x = u01() * Lx;
      p.y = u01() * Ly;
      p.is_small = (t >= cfg.n_large) ? 1 : 0;
      p.r = p.is_small ? cfg.r_small : cfg.r_large;
      p.f0 = p.is_small ? f_small_use : f_large_use;
      p.rc = cfg.pin_cut_mult * p.r;
      p.rc2 = p.rc * p.rc;
      if (cfg.pin_mode == 0 || cfg.pin_mode == 1) {
        p.f_at_rc = cfg.pin_shift ? p.f0 * cfg.pin_cut_mult * exp(-0.5 * cfg.pin_cut_mult * cfg.pin_cut_mult) : 0.0;
      } else {
        double qc = 1.0 + 0.5 * cfg.pin_cut_mult * cfg.pin_cut_mult;
        p.f_at_rc = cfg.pin_shift ? p.f0 * cfg.pin_cut_mult / (qc * qc) : 0.0;
      }
      pins.push_back(p);
    }
  }

  double compute_forces(const vector<double>& x, const vector<double>& y,
                      double drive, vector<double>& fx, vector<double>& fy,
                      double& rmin2, int pin_active = 1, double* U_out = nullptr) const {
    double U = 0.0;
    fill(fx.begin(), fx.end(), drive);
    fill(fy.begin(), fy.end(), 0.0);
    rmin2 = 1e30;
    // Symmetric pair loop for vortex-vortex (enforces exact Newton's 3rd law!)
    for (int i = 0; i < n; i++) {
      double xi = x[i], yi = y[i];
      if (cfg.wb_mode != 0) {
        fx[i] += wb_force(xi);
        if (U_out) U += wb_pot(xi);
      }
      if (U_out) U -= drive * xi;
      double fxi = 0.0, fyi = 0.0;
      for (int t = i + 1; t < n; t++) {
        double dx0 = wrapx(xi - x[t]);
        double dy0 = wrapy(yi - y[t]);
        double dfx = 0.0, dfy = 0.0;
        if (!cfg.vv_periodic) {
          add_vv_pair(dx0, dy0, dfx, dfy, rmin2, U_out ? &U : nullptr);
        } else {
          int mx_lo = (mx_max == 0) ? 0 : (fabs(dx0) + vv_rc > Lx ? -mx_max : 0);
          int mx_hi = (mx_max == 0) ? 0 : (fabs(dx0) + vv_rc > Lx ? mx_max : 0);
          int my_lo = (my_max == 0) ? 0 : (fabs(dy0) + vv_rc > Ly ? -my_max : 0);
          int my_hi = (my_max == 0) ? 0 : (fabs(dy0) + vv_rc > Ly ? my_max : 0);
          if (mx_max == 1) {
            mx_lo = (dx0 - Lx > -vv_rc) ? -1 : 0;
            mx_hi = (dx0 + Lx < vv_rc) ? 1 : 0;
          }
          if (my_max == 1) {
            my_lo = (dy0 - Ly > -vv_rc) ? -1 : 0;
            my_hi = (dy0 + Ly < vv_rc) ? 1 : 0;
          }
          for (int mx = mx_lo; mx <= mx_hi; mx++) {
            double dx = dx0 + mx * Lx;
            if (fabs(dx) >= vv_rc) continue;
            for (int my = my_lo; my <= my_hi; my++) {
              double dy = dy0 + my * Ly;
              if (fabs(dy) >= vv_rc) continue;
              add_vv_pair(dx, dy, dfx, dfy, rmin2, U_out ? &U : nullptr);
            }
          }
        }
        fxi += dfx;
        fyi += dfy;
        fx[t] -= dfx;
        fy[t] -= dfy;
      }
      fx[i] += fxi;
      fy[i] += fyi;
    }
    if (pin_active && !pins.empty()) {
      for (int i = 0; i < n; i++) {
        double xi = x[i], yi = y[i];
        double fxi = fx[i], fyi = fy[i];
        for (const auto& p : pins) {
          double dx = wrapx(xi - p.x);
          if (fabs(dx) >= p.rc) continue;
          double dy = wrapy(yi - p.y);
          if (fabs(dy) >= p.rc) continue;
          pin_force_eval(p, dx, dy, fxi, fyi, U_out ? &U : nullptr);
        }
        fx[i] = fxi;
        fy[i] = fyi;
      }
    }
    if (U_out) *U_out = U;
    return 0.0;
  }

  // Exact archive-order force evaluation (for bit-for-bit archive reproduction)
  void compute_forces_archive(const vector<double>& x, const vector<double>& y,
                              double drive, vector<double>& fx, vector<double>& fy,
                              double& rmin2) const {
    auto awx = [&](double z) { return z - Lx * nearbyint(z / Lx); };
    auto awy = [&](double z) { return z - Ly * nearbyint(z / Ly); };
    rmin2 = 1e30;
    for (int i = 0; i < n; i++) {
      double f_wb = (cfg.wb_mode == 1) ? (-cfg.wb_amp * sin(4.0 * M_PI * x[i] / Lx)) : wb_force(x[i]);
      fx[i] = drive + f_wb;
      fy[i] = 0.0;
      for (int t = 0; t < n; t++) if (t != i) {
        double dx = awx(x[i] - x[t]), dy = awy(y[i] - y[t]), r2 = dx * dx + dy * dy;
        if (r2 > vv_rc2) continue;
        if (r2 < rmin2) rmin2 = r2;
        double w = exp(-sqrt(r2)) / (r2 + 0.001);
        fx[i] += dx * w;
        fy[i] += dy * w;
      }
      for (const auto& p : pins) {
        double dx = awx(x[i] - p.x), dy = awy(y[i] - p.y), r2 = dx * dx + dy * dy;
        if (r2 > p.rc2) continue;
        double w = p.f0 * exp(-0.5 * r2 / (p.r * p.r)) / p.r;
        fx[i] -= dx * w;
        fy[i] -= dy * w;
      }
    }
  }
};

static double interp_cross(const vector<pair<double, double>>& tr, double vc) {
  for (size_t k = 0; k < tr.size(); k++) {
    if (tr[k].second > vc) {
      if (k == 0) return tr[0].first;
      double d0 = tr[k - 1].first, v0 = tr[k - 1].second;
      double d1 = tr[k].first, v1 = tr[k].second;
      if (v1 == v0) return d1;
      return d0 + (vc - v0) / (v1 - v0) * (d1 - d0);
    }
  }
  return -1.0;
}

static double discrete_cross(const vector<pair<double, double>>& tr, double vc) {
  for (auto& kv : tr) if (kv.second > vc) return kv.first;
  return -1.0;
}

static double mean_vec(const vector<double>& v) {
  if (v.empty()) return 0.0;
  return accumulate(v.begin(), v.end(), 0.0) / v.size();
}
static double se_vec(const vector<double>& v) {
  if (v.size() < 2) return 0.0;
  double m = mean_vec(v), s = 0.0;
  for (double x : v) s += (x - m) * (x - m);
  return sqrt(s / (v.size() * (v.size() - 1)));
}
static double sd_vec(const vector<double>& v) {
  if (v.size() < 2) return 0.0;
  double m = mean_vec(v), s = 0.0;
  for (double x : v) s += (x - m) * (x - m);
  return sqrt(s / (v.size() - 1));
}

int main(int argc, char** argv) {
  Config cfg;
  for (int i = 1; i < argc; i++) {
    string a = argv[i];
    auto next = [&]() -> string { if (i + 1 >= argc) { cerr << "missing val for " << a << "\n"; exit(2); } return argv[++i]; };
    if (a == "--tag") cfg.tag = next();
    else if (a == "--out") cfg.out = next();
    else if (a == "--n") cfg.n = stoi(next());
    else if (a == "--Lx") cfg.Lx = stod(next());
    else if (a == "--Ly") cfg.Ly = stod(next());
    else if (a == "--L") { double v = stod(next()); cfg.Lx = v; cfg.Ly = v; }
    else if (a == "--n-large") cfg.n_large = stoi(next());
    else if (a == "--n-small") cfg.n_small = stoi(next());
    else if (a == "--r-large") cfg.r_large = stod(next());
    else if (a == "--f-large") cfg.f_large = stod(next());
    else if (a == "--r-small") cfg.r_small = stod(next());
    else if (a == "--f-small") cfg.f_small = stod(next());
    else if (a == "--pin-mode") cfg.pin_mode = stoi(next());
    else if (a == "--pin-cut-mult") cfg.pin_cut_mult = stod(next());
    else if (a == "--pin-shift") cfg.pin_shift = stoi(next());
    else if (a == "--vv-mode") cfg.vv_mode = stoi(next());
    else if (a == "--lam") cfg.lam = stod(next());
    else if (a == "--vv-rcut") cfg.vv_rcut = stod(next());
    else if (a == "--vv-periodic") cfg.vv_periodic = stoi(next());
    else if (a == "--vv-shift") cfg.vv_shift = stoi(next());
    else if (a == "--wb-mode") cfg.wb_mode = stoi(next());
    else if (a == "--wb-amp") cfg.wb_amp = stod(next());
    else if (a == "--tw-r") cfg.tw_r = stod(next());
    else if (a == "--integrator") cfg.integrator = stoi(next());
    else if (a == "--dt") cfg.dt = stod(next());
    else if (a == "--init-mode") cfg.init_mode = stoi(next());
    else if (a == "--anneal-steps") cfg.anneal_steps = stoi(next());
    else if (a == "--anneal-T0") cfg.anneal_T0 = stod(next());
    else if (a == "--sweep-mode") cfg.sweep_mode = stoi(next());
    else if (a == "--d-start") cfg.d_start = stod(next());
    else if (a == "--d-step") cfg.d_step = stod(next());
    else if (a == "--d-count") cfg.d_count = stoi(next());
    else if (a == "--steps") cfg.steps = stoi(next());
    else if (a == "--meas-frac") cfg.meas_frac = stod(next());
    else if (a == "--vc1") cfg.vc1 = stod(next());
    else if (a == "--vc2") cfg.vc2 = stod(next());
    else if (a == "--vc3") cfg.vc3 = stod(next());
    else if (a == "--reps") cfg.reps = stoi(next());
    else if (a == "--pin-seed-offset") cfg.pin_seed_offset = stoi(next());
    else if (a == "--arch-idx-mode") cfg.arch_idx_mode = stoi(next());
    else if (a == "--arch-sh") cfg.arch_sh = stoi(next());
    else if (a == "--arch-A-from-idx") cfg.arch_A_from_idx = stoi(next());
    else if (a == "--save-trace") cfg.save_trace = stoi(next());
    else if (a == "--do-cage-k") cfg.do_cage_k = stoi(next());
    else if (a == "--check-energy") cfg.check_energy = stoi(next());
    else if (a == "--vv-pref") cfg.vv_pref = stod(next());
    else if (a == "--exact-k1-check") cfg.exact_k1_check = stoi(next());
    else if (a == "--meas-psi6") cfg.meas_psi6 = stoi(next());
    else if (a == "--step-lim") cfg.step_lim = stod(next());
    else { cerr << "unknown arg " << a << "\n"; return 2; }
  }

  g_k1.init();
  if (cfg.exact_k1_check) {
    double max_rel_k1 = 0.0, max_rel_k0 = 0.0;
    for (int i = 0; i < 5000; i++) {
      double r = 0.015 * exp(log(10.0 / 0.015) * (i + 0.37123) / 5000.0);
      double e1 = fabs(g_k1.eval_k1(r) - cyl_bessel_k(1, r)) / cyl_bessel_k(1, r);
      double e0 = fabs(g_k1.eval_k0(r) - cyl_bessel_k(0, r)) / cyl_bessel_k(0, r);
      max_rel_k1 = max(max_rel_k1, e1);
      max_rel_k0 = max(max_rel_k0, e0);
    }
    cout << setprecision(12) << "K1_table_max_rel=" << max_rel_k1 << " K0_table_max_rel=" << max_rel_k0 << "\n";
  }

  auto t0 = chrono::steady_clock::now();
  int R = cfg.reps;
  int D = cfg.d_count;
  vector<double> disc1(R, -1), jc1(R, -1), jc2(R, -1), jc3(R, -1);
  vector<double> jc1_dn(R, -1), jc2_dn(R, -1), jc3_dn(R, -1);
  vector<double> rmin_all(R, 1e30), rmin_prod_all(R, 1e30), max_newton_err(R, 0.0), max_fd_err(R, 0.0), max_disp_err(R, 0.0);
  vector<double> cage_k_all(R, 0.0), psi6_d0_all(R, 0.0), psi6_end_all(R, 0.0);
  vector<int> substeps_used(R, 0);
  vector<double> v_first_half_diff(R, 0.0);
  vector<double> pinned_frac_end(R, 0.0);
  vector<vector<double>> traces_up(R, vector<double>(D, 0.0));
  vector<vector<double>> traces_dn(R, vector<double>(D, 0.0));
  vector<double> drives(D);
  for (int j = 0; j < D; j++) drives[j] = cfg.d_start + j * cfg.d_step;

  int abort_flag = 0;
  #pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < R; i++) {
    Sim sim(cfg);
    long long seed = cfg.arch_idx_mode ? (4982LL * 1000000000LL + cfg.arch_sh * 1000000LL + i)
                                       : (900000000000LL + cfg.pin_seed_offset * 1000LL + i);
    mt19937_64 rng(seed);
    auto gauss = [&]() { return normal_distribution<double>()(rng); };
    double f_small_use = cfg.arch_A_from_idx ? (0.15 + 0.04 * (i % 5)) : cfg.f_small;
    sim.build_pins(i, f_small_use, cfg.f_large);

    int n = cfg.n;
    vector<double> x(n), y(n), fx(n), fy(n);
    vector<double> k1x(n), k1y(n), k2x(n), k2y(n), k3x(n), k3y(n), k4x(n), k4y(n), tx(n), ty(n);

    if (cfg.init_mode == 0) {
      int sqL = (int)round(sqrt((double)n));
      for (int p = 0; p < n; p++) {
        x[p] = (p % sqL) + 0.03 * gauss();
        y[p] = (p / sqL) + 0.03 * gauss();
      }
    } else if (cfg.init_mode == 3) {
      int sqL = (int)round(sqrt((double)n));
      for (int p = 0; p < n; p++) {
        x[p] = (p % sqL) * (cfg.Lx / sqL) + 0.03 * gauss();
        y[p] = (p / sqL) * (cfg.Ly / sqL) + 0.03 * gauss();
      }
    } else if (cfg.init_mode == 1) {
      // Near-triangular lattice scaled to Lx x Ly
      int ny = max(1, (int)round(sqrt(n * (cfg.Ly / cfg.Lx) * (2.0 / sqrt(3.0)))));
      int nx = (n + ny - 1) / ny;
      double ax = cfg.Lx / nx;
      double ay = cfg.Ly / ny;
      for (int p = 0; p < n; p++) {
        int r = p / nx, c = p % nx;
        x[p] = sim.modx((c + 0.5 * (r & 1)) * ax + 0.03 * gauss());
        y[p] = sim.mody((r + 0.5) * ay + 0.03 * gauss());
      }
    } else {
      for (int p = 0; p < n; p++) {
        x[p] = generate_canonical<double, 53>(rng) * cfg.Lx;
        y[p] = generate_canonical<double, 53>(rng) * cfg.Ly;
      }
    }

    // Energy / gradient / Newton's 3rd law check on replica 0
    if (cfg.check_energy && i == 0 && cfg.vv_mode == 1) {
      double rmin2 = 1e30, U0 = 0.0;
      Config tmpc = cfg; tmpc.wb_mode = 0;
      Sim sim_vv(tmpc);
      sim_vv.compute_forces(x, y, 0.0, fx, fy, rmin2, 0, &U0);
      double sx = 0.0, sy = 0.0;
      for (int p = 0; p < n; p++) { sx += fx[p]; sy += fy[p]; }
      max_newton_err[i] = hypot(sx, sy);
      // Finite difference force check with pins + vv + wb
      sim.compute_forces(x, y, 0.05, fx, fy, rmin2, 1, &U0);
      double h = 1e-6, maxe = 0.0;
      for (int p = 0; p < min(n, 10); p++) {
        double Up, Um, rm;
        vector<double> dfx(n), dfy(n);
        double orig = x[p];
        x[p] = orig + h; sim.compute_forces(x, y, 0.05, dfx, dfy, rm, 1, &Up);
        x[p] = orig - h; sim.compute_forces(x, y, 0.05, dfx, dfy, rm, 1, &Um);
        x[p] = orig;
        double ffd = -(Up - Um) / (2 * h);
        maxe = max(maxe, fabs(ffd - fx[p]));
        orig = y[p];
        y[p] = orig + h; sim.compute_forces(x, y, 0.05, dfx, dfy, rm, 1, &Up);
        y[p] = orig - h; sim.compute_forces(x, y, 0.05, dfx, dfy, rm, 1, &Um);
        y[p] = orig;
        ffd = -(Up - Um) / (2 * h);
        maxe = max(maxe, fabs(ffd - fy[p]));
      }
      max_fd_err[i] = maxe;
    }

    auto compute_psi6 = [&]() -> double {
      // 6-nearest-neighbor hexatic bond orientational order <|psi_6|>
      double sum = 0.0;
      array<pair<double, double>, 6> nn;
      for (int p = 0; p < n; p++) {
        vector<pair<double, double>> ds;
        ds.reserve(n - 1);
        for (int q = 0; q < n; q++) if (q != p) {
          double dx = sim.wrapx(x[q] - x[p]), dy = sim.wrapy(y[q] - y[p]);
          ds.push_back({dx * dx + dy * dy, atan2(dy, dx)});
        }
        nth_element(ds.begin(), ds.begin() + min(6, (int)ds.size()), ds.end());
        int m = min(6, (int)ds.size());
        double cr = 0.0, ci = 0.0;
        for (int k = 0; k < m; k++) { cr += cos(6.0 * ds[k].second); ci += sin(6.0 * ds[k].second); }
        sum += hypot(cr, ci) / m;
      }
      return sum / n;
    };

    double last_fmax = 0.0;
    auto step_dyn = [&](double drive, double dt, double& rmin2, int pin_act, bool wrap_pos) -> double {
      auto raw_step = [&](double dt_use, double& rm_out, double& fmax_out) -> double {
        double avg_dx = 0.0;
        fmax_out = 0.0;
        if (cfg.integrator == 0) {
          if (cfg.vv_mode == 0 && cfg.arch_idx_mode) {
            sim.compute_forces_archive(x, y, drive, fx, fy, rm_out);
          } else {
            sim.compute_forces(x, y, drive, fx, fy, rm_out, pin_act);
          }
          for (int p = 0; p < n; p++) {
            double f2 = fx[p] * fx[p] + fy[p] * fy[p];
            if (f2 > fmax_out) fmax_out = f2;
            x[p] += dt_use * fx[p]; y[p] += dt_use * fy[p];
            avg_dx += fx[p];
            if (wrap_pos) { x[p] = sim.modx(x[p]); y[p] = sim.mody(y[p]); }
          }
          fmax_out = sqrt(fmax_out);
          return avg_dx / n;
        } else if (cfg.integrator == 1) {
          sim.compute_forces(x, y, drive, k1x, k1y, rm_out, pin_act);
          for (int p = 0; p < n; p++) {
            double f2 = k1x[p] * k1x[p] + k1y[p] * k1y[p];
            if (f2 > fmax_out) fmax_out = f2;
            tx[p] = x[p] + dt_use * k1x[p]; ty[p] = y[p] + dt_use * k1y[p];
          }
          fmax_out = sqrt(fmax_out);
          double rm2;
          sim.compute_forces(tx, ty, drive, k2x, k2y, rm2, pin_act);
          rm_out = min(rm_out, rm2);
          for (int p = 0; p < n; p++) {
            double vx = 0.5 * (k1x[p] + k2x[p]), vy = 0.5 * (k1y[p] + k2y[p]);
            x[p] += dt_use * vx; y[p] += dt_use * vy;
            avg_dx += vx;
            if (wrap_pos) { x[p] = sim.modx(x[p]); y[p] = sim.mody(y[p]); }
          }
          return avg_dx / n;
        } else {
          double rm2;
          sim.compute_forces(x, y, drive, k1x, k1y, rm_out, pin_act);
          for (int p = 0; p < n; p++) {
            double f2 = k1x[p] * k1x[p] + k1y[p] * k1y[p];
            if (f2 > fmax_out) fmax_out = f2;
            tx[p] = x[p] + 0.5 * dt_use * k1x[p]; ty[p] = y[p] + 0.5 * dt_use * k1y[p];
          }
          fmax_out = sqrt(fmax_out);
          sim.compute_forces(tx, ty, drive, k2x, k2y, rm2, pin_act); rm_out = min(rm_out, rm2);
          for (int p = 0; p < n; p++) { tx[p] = x[p] + 0.5 * dt_use * k2x[p]; ty[p] = y[p] + 0.5 * dt_use * k2y[p]; }
          sim.compute_forces(tx, ty, drive, k3x, k3y, rm2, pin_act); rm_out = min(rm_out, rm2);
          for (int p = 0; p < n; p++) { tx[p] = x[p] + dt_use * k3x[p]; ty[p] = y[p] + dt_use * k3y[p]; }
          sim.compute_forces(tx, ty, drive, k4x, k4y, rm2, pin_act); rm_out = min(rm_out, rm2);
          for (int p = 0; p < n; p++) {
            double vx = (k1x[p] + 2.0 * k2x[p] + 2.0 * k3x[p] + k4x[p]) / 6.0;
            double vy = (k1y[p] + 2.0 * k2y[p] + 2.0 * k3y[p] + k4y[p]) / 6.0;
            x[p] += dt_use * vx; y[p] += dt_use * vy;
            avg_dx += vx;
            if (wrap_pos) { x[p] = sim.modx(x[p]); y[p] = sim.mody(y[p]); }
          }
          return avg_dx / n;
        }
      };

      int nsub = 1;
      if (cfg.step_lim > 0.0 && cfg.integrator != 0 && last_fmax * dt > cfg.step_lim) {
        nsub = min(cfg.max_substeps, max(2, (int)ceil(last_fmax * dt / cfg.step_lim)));
        substeps_used[i] += nsub - 1;
      }
      double vsum = 0.0;
      rmin2 = 1e30;
      double dts = dt / nsub;
      double fmx = 0.0;
      for (int s = 0; s < nsub; s++) {
        double rm, fm;
        vsum += raw_step(dts, rm, fm);
        rmin2 = min(rmin2, rm);
        fmx = fm;
      }
      last_fmax = fmx;
      return vsum / nsub;
    };

    double rmin2_rep = 1e30, rmin2_prod = 1e30;
    // Thermal annealing / zero-drive relaxation (only for init_mode 1 or 2)
    if (cfg.init_mode == 1 || cfg.init_mode == 2) {
      int ast = cfg.anneal_steps;
      for (int k = 0; k < ast; k++) {
        double rm2;
        step_dyn(0.0, cfg.dt, rm2, 1, true);
        rmin2_rep = min(rmin2_rep, rm2);
        double frac = (double)k / max(1, ast);
        if (frac < 0.7 && cfg.anneal_T0 > 0.0) {
          double T = cfg.anneal_T0 * pow(1.0 - frac / 0.7, 2);
          double sig = min(0.04, sqrt(2.0 * T * cfg.dt));
          for (int p = 0; p < n; p++) {
            x[p] = sim.modx(x[p] + sig * gauss());
            y[p] = sim.mody(y[p] + sig * gauss());
          }
        }
      }
    }
    if (cfg.meas_psi6) psi6_d0_all[i] = compute_psi6();

    if (cfg.do_cage_k) {
      // Measure average single-vortex elastic cage stiffness k_eff (without pins, or with pins)
      double rm2;
      sim.compute_forces(x, y, 0.0, fx, fy, rm2, 0);
      double ksum = 0.0;
      double eps = 1e-4;
      int sample_n = min(n, 20);
      for (int p = 0; p < sample_n; p++) {
        double orig = x[p];
        x[p] = orig + eps; sim.compute_forces(x, y, 0.0, k1x, k1y, rm2, 0); double fp = k1x[p];
        x[p] = orig - eps; sim.compute_forces(x, y, 0.0, k1x, k1y, rm2, 0); double fm = k1x[p];
        x[p] = orig;
        ksum += -(fp - fm) / (2.0 * eps);
      }
      cage_k_all[i] = ksum / sample_n;
    }

    vector<double> x0 = x, y0 = y;
    auto run_sweep = [&](bool up, vector<double>& trace_out) {
      int k_start = (int)round((1.0 - cfg.meas_frac) * cfg.steps);
      int k_mid = k_start + (cfg.steps - k_start) / 2;
      double max_diff_fh = 0.0;
      double max_de = 0.0;
      for (int jj = 0; jj < D; jj++) {
        int j = up ? jj : (D - 1 - jj);
        double drive = drives[j];
        if (cfg.sweep_mode == 2) { x = x0; y = y0; }
        double sum_v = 0.0, sum_v1 = 0.0, sum_v2 = 0.0;
        int c_all = 0, c1 = 0, c2 = 0;
        double sum_dx_exact = 0.0;
        bool wrap_pos = !(cfg.vv_mode == 0 && cfg.arch_idx_mode);
        for (int k = 0; k < cfg.steps; k++) {
          double rm2;
          double v_inst = step_dyn(drive, cfg.dt, rm2, 1, wrap_pos);
          if (!isfinite(v_inst)) { abort_flag = 1; return; }
          rmin2_rep = min(rmin2_rep, rm2);
          rmin2_prod = min(rmin2_prod, rm2);
          if (k >= k_start) {
            sum_v += v_inst;
            c_all++;
            sum_dx_exact += v_inst * cfg.dt;
            if (k < k_mid) { sum_v1 += v_inst; c1++; }
            else { sum_v2 += v_inst; c2++; }
          }
        }
        double avg = sum_v / max(1, c_all);
        double avg1 = sum_v1 / max(1, c1);
        double avg2 = sum_v2 / max(1, c2);
        max_diff_fh = max(max_diff_fh, fabs(avg2 - avg1));
        trace_out[j] = avg;
        max_de = max(max_de, fabs(avg - sum_dx_exact / (max(1, c_all) * cfg.dt)));
        if (jj == 0 && up && !sim.pins.empty()) {
          int pinned = 0;
          for (int p = 0; p < n; p++) {
            for (const auto& pin : sim.pins) {
              double dx = sim.wrapx(x[p] - pin.x), dy = sim.wrapy(y[p] - pin.y);
              if (dx * dx + dy * dy < pin.r * pin.r) { pinned++; break; }
            }
          }
          pinned_frac_end[i] = (double)pinned / n;
        }
      }
      v_first_half_diff[i] = max_diff_fh;
      max_disp_err[i] = max_de;
    };

    if (cfg.sweep_mode == 0 || cfg.sweep_mode == 2) {
      run_sweep(true, traces_up[i]);
    } else if (cfg.sweep_mode == 1) {
      run_sweep(false, traces_dn[i]);
    } else if (cfg.sweep_mode == 3) {
      run_sweep(true, traces_up[i]);
      run_sweep(false, traces_dn[i]);
    }
    rmin_all[i] = sqrt(rmin2_rep);
    rmin_prod_all[i] = sqrt(rmin2_prod);
    if (cfg.meas_psi6) psi6_end_all[i] = compute_psi6();

    vector<pair<double, double>> tu(D), td(D);
    for (int j = 0; j < D; j++) { tu[j] = {drives[j], traces_up[i][j]}; td[j] = {drives[j], traces_dn[i][j]}; }
    if (cfg.sweep_mode != 1) {
      disc1[i] = discrete_cross(tu, cfg.vc1);
      jc1[i] = interp_cross(tu, cfg.vc1);
      jc2[i] = interp_cross(tu, cfg.vc2);
      jc3[i] = interp_cross(tu, cfg.vc3);
    }
    if (cfg.sweep_mode == 1 || cfg.sweep_mode == 3) {
      jc1_dn[i] = interp_cross(td, cfg.vc1);
      jc2_dn[i] = interp_cross(td, cfg.vc2);
      jc3_dn[i] = interp_cross(td, cfg.vc3);
    }
  }

  if (abort_flag) { cerr << "ABORT: non-finite velocity!\n"; return 3; }

  auto t1 = chrono::steady_clock::now();
  double elapsed = chrono::duration<double>(t1 - t0).count();

  auto stats_pos = [](const vector<double>& arr) -> tuple<int, int, double, double, double> {
    vector<double> ok;
    int neg = 0;
    for (double v : arr) { if (v >= 0) ok.push_back(v); else neg++; }
    if (ok.empty()) return {0, neg, -1.0, 0.0, 0.0};
    return {(int)ok.size(), neg, mean_vec(ok), se_vec(ok), sd_vec(ok)};
  };

  auto [n1, neg1, m1, se1, sd1] = stats_pos(jc1);
  auto [n2, neg2, m2, se2, sd2] = stats_pos(jc2);
  auto [n3, neg3, m3, se3, sd3] = stats_pos(jc3);
  auto [nd1, negd1, md1, sed1, sdd1] = stats_pos(disc1);
  auto [n1d, neg1d, m1d, se1d, sd1d] = stats_pos(jc1_dn);
  auto [n2d, neg2d, m2d, se2d, sd2d] = stats_pos(jc2_dn);
  auto [n3d, neg3d, m3d, se3d, sd3d] = stats_pos(jc3_dn);

  double rmin_global = *min_element(rmin_all.begin(), rmin_all.end());
  double rmin_prod_global = *min_element(rmin_prod_all.begin(), rmin_prod_all.end());
  int total_extra_substeps = accumulate(substeps_used.begin(), substeps_used.end(), 0);
  double newton_err = *max_element(max_newton_err.begin(), max_newton_err.end());
  double fd_err = *max_element(max_fd_err.begin(), max_fd_err.end());
  double fh_max = *max_element(v_first_half_diff.begin(), v_first_half_diff.end());
  double fh_mean = mean_vec(v_first_half_diff);
  double cage_k_mean = mean_vec(cage_k_all);
  double cage_k_se = se_vec(cage_k_all);

  // Peak forces & area fraction
  double fp_L = cfg.f_large * exp(-0.5);
  double fp_S = cfg.f_small * exp(-0.5);
  double area = cfg.Lx * cfg.Ly;
  double phi_L = cfg.n_large * M_PI * cfg.r_large * cfg.r_large / area;
  double phi_S = cfg.n_small * M_PI * cfg.r_small * cfg.r_small / area;

  ofstream out(cfg.out);
  out << setprecision(12);
  out << "{\n";
  out << "  \"tag\": \"" << cfg.tag << "\",\n";
  out << "  \"elapsed_s\": " << elapsed << ",\n";
  out << "  \"params\": {"
      << "\"n\":" << cfg.n << ",\"Lx\":" << cfg.Lx << ",\"Ly\":" << cfg.Ly
      << ",\"n_large\":" << cfg.n_large << ",\"n_small\":" << cfg.n_small
      << ",\"r_large\":" << cfg.r_large << ",\"f_large\":" << cfg.f_large
      << ",\"r_small\":" << cfg.r_small << ",\"f_small\":" << cfg.f_small
      << ",\"pin_mode\":" << cfg.pin_mode << ",\"pin_cut_mult\":" << cfg.pin_cut_mult
      << ",\"pin_shift\":" << cfg.pin_shift << ",\"vv_mode\":" << cfg.vv_mode
      << ",\"lam\":" << cfg.lam << ",\"vv_rcut\":" << cfg.vv_rcut
      << ",\"vv_periodic\":" << cfg.vv_periodic << ",\"vv_shift\":" << cfg.vv_shift
      << ",\"wb_mode\":" << cfg.wb_mode << ",\"wb_amp\":" << cfg.wb_amp
      << ",\"integrator\":" << cfg.integrator << ",\"dt\":" << cfg.dt
      << ",\"init_mode\":" << cfg.init_mode << ",\"anneal_steps\":" << cfg.anneal_steps
      << ",\"sweep_mode\":" << cfg.sweep_mode << ",\"d_start\":" << cfg.d_start
      << ",\"d_step\":" << cfg.d_step << ",\"d_count\":" << cfg.d_count
      << ",\"steps\":" << cfg.steps << ",\"meas_frac\":" << cfg.meas_frac
      << ",\"reps\":" << cfg.reps << ",\"pin_seed_offset\":" << cfg.pin_seed_offset
      << ",\"phi_L\":" << phi_L << ",\"phi_S\":" << phi_S
      << ",\"fp_L\":" << fp_L << ",\"fp_S\":" << fp_S
      << "},\n";
  out << "  \"diagnostics\": {"
      << "\"r_min\":" << rmin_global
      << ",\"r_min_prod\":" << rmin_prod_global
      << ",\"extra_substeps\":" << total_extra_substeps
      << ",\"psi6_d0\":" << mean_vec(psi6_d0_all)
      << ",\"psi6_end\":" << mean_vec(psi6_end_all)
      << ",\"newton_err\":" << newton_err
      << ",\"fd_err\":" << fd_err
      << ",\"fh_diff_mean\":" << fh_mean
      << ",\"fh_diff_max\":" << fh_max
      << ",\"cage_k_mean\":" << cage_k_mean
      << ",\"cage_k_se\":" << cage_k_se
      << ",\"pinned_frac_d0\":" << mean_vec(pinned_frac_end)
      << "},\n";
  out << "  \"summary\": {\n";
  out << "    \"disc_vc1\": {\"n\":" << nd1 << ",\"neg\":" << negd1 << ",\"mean\":" << md1 << ",\"se\":" << sed1 << ",\"sd\":" << sdd1 << "},\n";
  out << "    \"jc_vc1\": {\"vc\":" << cfg.vc1 << ",\"n\":" << n1 << ",\"neg\":" << neg1 << ",\"mean\":" << m1 << ",\"se\":" << se1 << ",\"sd\":" << sd1 << "},\n";
  out << "    \"jc_vc2\": {\"vc\":" << cfg.vc2 << ",\"n\":" << n2 << ",\"neg\":" << neg2 << ",\"mean\":" << m2 << ",\"se\":" << se2 << ",\"sd\":" << sd2 << "},\n";
  out << "    \"jc_vc3\": {\"vc\":" << cfg.vc3 << ",\"n\":" << n3 << ",\"neg\":" << neg3 << ",\"mean\":" << m3 << ",\"se\":" << se3 << ",\"sd\":" << sd3 << "},\n";
  out << "    \"jc_vc1_dn\": {\"vc\":" << cfg.vc1 << ",\"n\":" << n1d << ",\"neg\":" << neg1d << ",\"mean\":" << m1d << ",\"se\":" << se1d << ",\"sd\":" << sd1d << "},\n";
  out << "    \"jc_vc2_dn\": {\"vc\":" << cfg.vc2 << ",\"n\":" << n2d << ",\"neg\":" << neg2d << ",\"mean\":" << m2d << ",\"se\":" << se2d << ",\"sd\":" << sd2d << "},\n";
  out << "    \"jc_vc3_dn\": {\"vc\":" << cfg.vc3 << ",\"n\":" << n3d << ",\"neg\":" << neg3d << ",\"mean\":" << m3d << ",\"se\":" << se3d << ",\"sd\":" << sd3d << "}\n";
  out << "  },\n";
  out << "  \"drives\": [";
  for (int j = 0; j < D; j++) out << (j ? "," : "") << drives[j];
  out << "],\n";
  out << "  \"mean_v_up\": [";
  for (int j = 0; j < D; j++) {
    double s = 0.0; for (int i = 0; i < R; i++) s += traces_up[i][j];
    out << (j ? "," : "") << (s / R);
  }
  out << "],\n";
  out << "  \"se_v_up\": [";
  for (int j = 0; j < D; j++) {
    vector<double> col(R); for (int i = 0; i < R; i++) col[i] = traces_up[i][j];
    out << (j ? "," : "") << se_vec(col);
  }
  out << "],\n";
  out << "  \"mean_v_dn\": [";
  for (int j = 0; j < D; j++) {
    double s = 0.0; for (int i = 0; i < R; i++) s += traces_dn[i][j];
    out << (j ? "," : "") << (s / R);
  }
  out << "],\n";
  out << "  \"jc_vc1_reps\": [";
  for (int i = 0; i < R; i++) out << (i ? "," : "") << jc1[i];
  out << "],\n";
  out << "  \"jc_vc2_reps\": [";
  for (int i = 0; i < R; i++) out << (i ? "," : "") << jc2[i];
  out << "],\n";
  out << "  \"jc_vc3_reps\": [";
  for (int i = 0; i < R; i++) out << (i ? "," : "") << jc3[i];
  out << "],\n";
  out << "  \"jc_vc1_dn_reps\": [";
  for (int i = 0; i < R; i++) out << (i ? "," : "") << jc1_dn[i];
  out << "]";
  if (cfg.save_trace >= 2) {
    out << ",\n  \"traces_up\": [";
    for (int i = 0; i < R; i++) {
      out << (i ? "," : "") << "[";
      for (int j = 0; j < D; j++) out << (j ? "," : "") << traces_up[i][j];
      out << "]";
    }
    out << "]";
  }
  out << "\n}\n";
  out.close();

  cout << setprecision(5)
       << cfg.tag << " | t=" << elapsed << "s"
       << " | jc(0.01)=" << m1 << "+-" << se1
       << " jc(0.003)=" << m2 << "+-" << se2
       << " jc(0.001)=" << m3 << "+-" << se3
       << (cfg.sweep_mode == 3 || cfg.sweep_mode == 1 ? (" dn(0.01)=" + to_string(m1d).substr(0,7)) : "")
       << " | rmin=" << rmin_prod_global
       << " psi6=" << mean_vec(psi6_d0_all) << "->" << mean_vec(psi6_end_all)
       << " | fh=" << fh_mean
       << (cfg.do_cage_k ? (" k=" + to_string(cage_k_mean).substr(0,6)) : "")
       << (cfg.check_energy ? (" N3=" + to_string(newton_err) + " FD=" + to_string(fd_err)) : "")
       << "\n";
  return 0;
}
