#!/usr/bin/env python3
"""Pure Python 3 stdlib SVG figure generator for PC-4982."""
import gzip
import json
import math
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUNS = json.load(gzip.open(os.path.join(REPO, "submission/data/campaign_summary.json.gz"), "rt", encoding="utf-8"))
FIG_DIR = os.path.join(REPO, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


class SVG:
    def __init__(self, w, h, title):
        self.w, self.h = w, h
        self.el = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="DejaVu Sans, Arial, sans-serif">',
            f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
            f'<text x="{w/2:.1f}" y="26" text-anchor="middle" font-size="15" font-weight="bold" fill="#111827">{esc(title)}</text>',
        ]

    def text(self, x, y, s, size=11, anchor="middle", color="#1f2937", weight="normal", rot=None):
        tf = f' transform="rotate({rot} {x:.1f} {y:.1f})"' if rot is not None else ""
        self.el.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{color}"{tf}>{esc(s)}</text>')

    def line(self, x1, y1, x2, y2, color="#374151", w=1.2, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.el.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="{w}"{d}/>')

    def rect(self, x, y, w, h, fill="#2563eb", stroke="none", sw=0.8):
        self.el.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')

    def circle(self, cx, cy, r, fill="#2563eb", stroke="#ffffff", sw=0.8):
        self.el.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')

    def polyline(self, pts, color="#2563eb", w=2.0, dash=None):
        s = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.el.append(f'<polyline points="{s}" fill="none" stroke="{color}" stroke-width="{w}"{d}/>')

    def save(self, name):
        self.el.append("</svg>\n")
        with open(os.path.join(FIG_DIR, name), "w", encoding="utf-8") as f:
            f.write("\n".join(self.el))


def draw_axes(svg, x0, y0, pw, ph, xmin, xmax, ymin, ymax, xticks, yticks, xlabel, ylabel, xfmt="{:.2f}", yfmt="{:.2f}", logx=False, logy=False):
    def tx(x):
        u = (math.log10(x) - math.log10(xmin)) / (math.log10(xmax) - math.log10(xmin)) if logx else (x - xmin) / (xmax - xmin)
        return x0 + u * pw
    def ty(y):
        v = (math.log10(y) - math.log10(ymin)) / (math.log10(ymax) - math.log10(ymin)) if logy else (y - ymin) / (ymax - ymin)
        return y0 + ph - v * ph
    svg.rect(x0, y0, pw, ph, fill="#f9fafb", stroke="#d1d5db", sw=1.0)
    for xv in xticks:
        xp = tx(xv)
        svg.line(xp, y0, xp, y0 + ph, color="#e5e7eb", w=0.8)
        svg.line(xp, y0 + ph, xp, y0 + ph + 4, color="#374151", w=1.0)
        svg.text(xp, y0 + ph + 17, xfmt.format(xv), size=10, color="#374151")
    for yv in yticks:
        yp = ty(yv)
        svg.line(x0, yp, x0 + pw, yp, color="#e5e7eb", w=0.8)
        svg.line(x0 - 4, yp, x0, yp, color="#374151", w=1.0)
        svg.text(x0 - 8, yp + 3.5, yfmt.format(yv), size=10, anchor="end", color="#374151")
    svg.line(x0, y0 + ph, x0 + pw, y0 + ph, color="#111827", w=1.2)
    svg.line(x0, y0, x0, y0 + ph, color="#111827", w=1.2)
    svg.text(x0 + pw / 2, y0 + ph + 35, xlabel, size=11, weight="bold")
    svg.text(x0 - 46, y0 + ph / 2, ylabel, size=11, weight="bold", rot=-90)
    return tx, ty


def fig1_audit_ablation():
    svg = SVG(860, 390, "PC-4982 Audit: Interaction Law, Cutoff, Washboard & Transient Ablation")
    # Panel A: sh=0 and sh=3 (A=0.31), wb=0 interaction & cutoff bars
    cats = [
        ("arch rc=3", "g1_vv_arch_rc3_wb0_sh0", "g1_vv_arch_rc3_wb0_sh3"),
        ("K1 rc=3 hard", "g1_vv_k1_rc3_hard_wb0_sh0", "g1_vv_k1_rc3_hard_wb0_sh3"),
        ("K1 rc=5 sf", "g1_vv_k1_rc5_sf_wb0_sh0", "g1_vv_k1_rc5_sf_wb0_sh3"),
        ("K1 rc=7.5 per", "g1_wb0_conv_st4k_sh0", "g1_wb0_conv_st4k_sh3"),
        ("K1 rc=9 per", "g1_vv_k1_rc9_per_wb0_sh0", "g1_vv_k1_rc9_per_wb0_sh3"),
        ("pin cut=3", "g1_pincut3_hard_sh0", "g1_pincut3_hard_sh3"),
    ]
    x0, y0, pw, ph = 65, 58, 410, 260
    tx, ty = draw_axes(svg, x0, y0, pw, ph, -0.5, len(cats) - 0.5, 0.0, 0.115, [], [0, 0.02, 0.04, 0.06, 0.08, 0.10], "", "J_c (v_c = 0.01)")
    svg.text(x0 + pw / 2, y0 - 8, "(a) Force-Law & Cutoff Ablation (wb = 0)", size=12, weight="bold")
    bw = 22
    for i, (lab, t0, t3) in enumerate(cats):
        cx = tx(i)
        v0 = RUNS[t0]["summary"]["jc_vc1"]["mean"]; e0 = RUNS[t0]["summary"]["jc_vc1"]["se"]
        v3 = RUNS[t3]["summary"]["jc_vc1"]["mean"]; e3 = RUNS[t3]["summary"]["jc_vc1"]["se"]
        svg.rect(cx - bw - 1, ty(v0), bw, ty(0) - ty(v0), fill="#2563eb", stroke="#1e3a8a", sw=0.7)
        svg.line(cx - bw / 2 - 1, ty(v0 - e0), cx - bw / 2 - 1, ty(v0 + e0), color="#111827", w=1.1)
        svg.rect(cx + 1, ty(v3), bw, ty(0) - ty(v3), fill="#dc2626", stroke="#7f1d1d", sw=0.7)
        svg.line(cx + bw / 2 + 1, ty(v3 - e3), cx + bw / 2 + 1, ty(v3 + e3), color="#111827", w=1.1)
        svg.text(cx, y0 + ph + 16, lab, size=9, color="#374151")
    svg.rect(x0 + 14, y0 + 10, 12, 10, fill="#2563eb"); svg.text(x0 + 30, y0 + 19, "sh=0 (large only)", size=10, anchor="start")
    svg.rect(x0 + 150, y0 + 10, 12, 10, fill="#dc2626"); svg.text(x0 + 166, y0 + 19, "sh=3, A=0.31 (mixed)", size=10, anchor="start")

    # Panel B: Washboard vs zero vs localized twin planes (A=0.23)
    x1, y1, pw1, ph1 = 545, 58, 290, 260
    tx1, ty1 = draw_axes(svg, x1, y1, pw1, ph1, -0.3, 3.3, 0.05, 0.088, [0, 1, 2, 3], [0.05, 0.06, 0.07, 0.08], "Small-pin density shard (sh = n_S / 100)", "J_c (v_c = 0.01)", xfmt="{:.0f}")
    svg.text(x1 + pw1 / 2, y1 - 8, "(b) Washboard vs Twin Planes (A = 0.23)", size=12, weight="bold")
    series = [
        ("wb = 0 (clean)", ["g2_L200_only", "g2_mix_ns100_A23", "g2_mix_ns200_A23", "g2_mix_ns300_A23"], "#111827", None),
        ("wb = 0.08 sin", ["g1_wb08_sh0", "g1_wb08_sh1", "g1_wb08_sh2", "g1_wb08_sh3"], "#dc2626", "5,3"),
        ("2 twin planes 0.08", ["g1_twin08_sh0", "g1_twin08_sh1", "g1_twin08_sh2", "g1_twin08_sh3"], "#2563eb", None),
        ("2 twin planes 0.15", ["g1_twin15_sh0", "g1_twin15_sh1", "g1_twin15_sh2", "g1_twin15_sh3"], "#059669", None),
    ]
    for idx_s, (lab, tags, col, dash) in enumerate(series):
        pts = [(tx1(i), ty1(RUNS[t]["summary"]["jc_vc1"]["mean"])) for i, t in enumerate(tags)]
        svg.polyline(pts, color=col, w=2.0, dash=dash)
        for px, py in pts:
            svg.circle(px, py, 3.6, fill=col)
        ly = y1 + 14 + idx_s * 15
        svg.line(x1 + 12, ly, x1 + 28, ly, color=col, w=2.0, dash=dash)
        svg.text(x1 + 33, ly + 3.5, lab, size=9.5, anchor="start")
    svg.save("fig1_audit_ablation.svg")


def fig2_quadrature_law():
    svg = SVG(760, 400, "Approximate v_c-Dependent Quadrature Combination (cf. Matsushita & Kiuchi 2018)")
    x0, y0, pw, ph = 72, 58, 355, 290
    tx, ty = draw_axes(svg, x0, y0, pw, ph, 0.04, 0.18, 0.04, 0.18,
                       [0.05, 0.08, 0.11, 0.14, 0.17], [0.05, 0.08, 0.11, 0.14, 0.17],
                       "Quadrature Baseline sqrt(J_c(L)^2 + J_c(S)^2)", "Measured Mixed J_c(L+S) (v_c = 0.01)", xfmt="{:.2f}", yfmt="{:.2f}")
    svg.line(tx(0.04), ty(0.04), tx(0.18), ty(0.18), color="#111827", w=1.5, dash="5,4")
    svg.text(tx(0.142), ty(0.162), "y = x (quadrature baseline)", size=9.2, anchor="middle", color="#111827")

    jL = RUNS["g2_L200_only"]["summary"]["jc_vc1"]["mean"]
    sL = RUNS["g2_L200_only"]["summary"]["jc_vc1"]["se"]
    jL2 = RUNS["g2_L200_only"]["summary"]["jc_vc2"]["mean"]
    sL2 = RUNS["g2_L200_only"]["summary"]["jc_vc2"]["se"]
    colors = {15: "#0284c7", 23: "#2563eb", 31: "#7c3aed", 45: "#dc2626"}
    pts_g = []
    pts_v2 = []
    for A in [15, 23, 31, 45]:
        for ns in [100, 200, 300, 500, 800]:
            jS = RUNS[f"g2_Sonly_ns{ns}_A{A}"]["summary"]["jc_vc1"]["mean"]
            sS = RUNS[f"g2_Sonly_ns{ns}_A{A}"]["summary"]["jc_vc1"]["se"]
            jM = RUNS[f"g2_mix_ns{ns}_A{A}"]["summary"]["jc_vc1"]["mean"]
            sM = RUNS[f"g2_mix_ns{ns}_A{A}"]["summary"]["jc_vc1"]["se"]
            q = math.hypot(jL, jS)
            sq = math.hypot(jL * sL, jS * sS) / q
            rq = jM / q
            srq = rq * math.hypot(sM / jM, sq / q)
            svg.circle(tx(q), ty(jM), 4.2, fill=colors[A])
            pts_g.append((q, jM, jL + jS, srq, "Gauss"))
            jS2 = RUNS[f"g2_Sonly_ns{ns}_A{A}"]["summary"]["jc_vc2"]["mean"]
            sS2 = RUNS[f"g2_Sonly_ns{ns}_A{A}"]["summary"]["jc_vc2"]["se"]
            jM2 = RUNS[f"g2_mix_ns{ns}_A{A}"]["summary"]["jc_vc2"]["mean"]
            sM2 = RUNS[f"g2_mix_ns{ns}_A{A}"]["summary"]["jc_vc2"]["se"]
            q2 = math.hypot(jL2, jS2)
            sq2 = math.hypot(jL2 * sL2, jS2 * sS2) / q2
            rq2 = jM2 / q2
            srq2 = rq2 * math.hypot(sM2 / jM2, sq2 / q2)
            pts_v2.append((q2, jM2, jL2 + jS2, srq2))
    for ns in [100, 300]:
        jS = RUNS[f"g2_fixU0_L0_S{ns}"]["summary"]["jc_vc1"]["mean"]
        sS = RUNS[f"g2_fixU0_L0_S{ns}"]["summary"]["jc_vc1"]["se"]
        jM = RUNS[f"g2_fixU0_L200_S{ns}"]["summary"]["jc_vc1"]["mean"]
        sM = RUNS[f"g2_fixU0_L200_S{ns}"]["summary"]["jc_vc1"]["se"]
        q = math.hypot(jL, jS)
        sq = math.hypot(jL * sL, jS * sS) / q
        srq = (jM / q) * math.hypot(sM / jM, sq / q)
        svg.rect(tx(q) - 4, ty(jM) - 4, 8, 8, fill="#059669", stroke="#ffffff", sw=0.8)
        pts_g.append((q, jM, jL + jS, srq, "fixU0"))
    jLl = RUNS["g2_lorentz_L200_S0_A23"]["summary"]["jc_vc1"]["mean"]
    sLl = RUNS["g2_lorentz_L200_S0_A23"]["summary"]["jc_vc1"]["se"]
    for A in [23, 31]:
        jS = RUNS[f"g2_lorentz_L0_S300_A{A}"]["summary"]["jc_vc1"]["mean"]
        sS = RUNS[f"g2_lorentz_L0_S300_A{A}"]["summary"]["jc_vc1"]["se"]
        jM = RUNS[f"g2_lorentz_L200_S300_A{A}"]["summary"]["jc_vc1"]["mean"]
        sM = RUNS[f"g2_lorentz_L200_S300_A{A}"]["summary"]["jc_vc1"]["se"]
        q = math.hypot(jLl, jS)
        sq = math.hypot(jLl * sLl, jS * sS) / q
        srq = (jM / q) * math.hypot(sM / jM, sq / q)
        svg.rect(tx(q) - 4, ty(jM) - 4, 8, 8, fill="#d97706", stroke="#ffffff", sw=0.8)
        pts_g.append((q, jM, jLl + jS, srq, "Lor"))

    # Panel B: Compare M/Quad (vc=0.01 and vc=0.003) with ±1 combined SE vs M/Lin (vc=0.01)
    x1, y1, pw1, ph1 = 485, 58, 250, 290
    tx1, ty1 = draw_axes(svg, x1, y1, pw1, ph1, 0.04, 0.22, 0.65, 1.33,
                         [0.05, 0.10, 0.15, 0.20], [0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30],
                         "J_c(L) + J_c(S) (linear sum)", "Additivity Ratio", xfmt="{:.2f}", yfmt="{:.2f}")
    svg.line(x1, ty1(1.0), x1 + pw1, ty1(1.0), color="#111827", w=1.4, dash="5,4")
    svg.text(x1 + pw1 / 2, y1 - 8, "(b) v_c-Dependent Deviation vs Quad & Lin", size=11.5, weight="bold")
    svg.text(x0 + pw / 2, y0 - 8, "(a) Quadrature Baseline Comparison (v_c = 0.01)", size=11.5, weight="bold")
    for q2, jM2, lin2, srq2 in pts_v2:
        rq2 = jM2 / q2
        svg.line(tx1(lin2), ty1(rq2 - srq2), tx1(lin2), ty1(rq2 + srq2), color="#059669", w=0.9)
        svg.circle(tx1(lin2), ty1(rq2), 3.3, fill="#059669")
    for q, jM, lin, srq, kind in pts_g:
        rq = jM / q
        svg.line(tx1(lin), ty1(rq - srq), tx1(lin), ty1(rq + srq), color="#2563eb", w=0.9)
        svg.circle(tx1(lin), ty1(rq), 3.3, fill="#2563eb")
        svg.circle(tx1(lin), ty1(jM / lin), 3.3, fill="#dc2626")
    svg.circle(x1 + 14, ty1(1.298), 3.6, fill="#059669"); svg.text(x1 + 22, ty1(1.298) + 3.0, "M/Q vc=0.003 (1.102; 20/20 >2 SE)", size=8.6, anchor="start")
    svg.circle(x1 + 14, ty1(1.262), 3.6, fill="#2563eb"); svg.text(x1 + 22, ty1(1.262) + 3.0, "M/Q vc=0.01 (1.029; 12/20 >2 SE)", size=8.6, anchor="start")
    svg.circle(x1 + 14, ty1(1.226), 3.6, fill="#dc2626"); svg.text(x1 + 22, ty1(1.226) + 3.0, "M/Lin vc=0.01 (mean 0.755)", size=8.6, anchor="start")
    # Legend in panel A
    for k, (lab, col, sq) in enumerate([
        ("Gauss A=0.15", "#0284c7", 0), ("Gauss A=0.23", "#2563eb", 0),
        ("Gauss A=0.31", "#7c3aed", 0), ("Gauss A=0.45", "#dc2626", 0),
        ("Fixed U_0=0.0475", "#059669", 1), ("Lorentzian core", "#d97706", 1),
    ]):
        ly = y0 + 16 + k * 15
        if sq: svg.rect(x0 + 12, ly - 4, 8, 8, fill=col)
        else: svg.circle(x0 + 16, ly, 4.0, fill=col)
        svg.text(x0 + 26, ly + 3.5, lab, size=9.5, anchor="start")
    svg.save("fig2_quadrature_law.svg")


def fig3_budgets_and_scaling():
    svg = SVG(840, 390, "Fixed-Budget Inversion and Collective Density Scaling (wb = 0, exact K1)")
    # Panel A: Budget comparison vs small-pin fraction x_S
    x0, y0, pw, ph = 66, 58, 345, 275
    tx, ty = draw_axes(svg, x0, y0, pw, ph, -0.05, 1.05, 0.04, 0.25,
                       [0.0, 0.25, 0.50, 0.75, 1.0], [0.05, 0.10, 0.15, 0.20, 0.25],
                       "Fraction replaced by small pins (x_S)", "J_c (v_c = 0.01)", xfmt="{:.2f}", yfmt="{:.2f}")
    svg.text(x0 + pw / 2, y0 - 8, "(a) Fixed Force Budget vs Fixed Area (phi = 0.227)", size=11.5, weight="bold")
    s_fp = [(0.0, "g2_Lonly_nl400"), (0.25, "g2_bud_Fp_L300_S100"), (0.5, "g2_bud_Fp_L200_S200"),
            (0.75, "g2_bud_Fp_L100_S300"), (1.0, "g2_bud_Fp_L0_S400")]
    s_afp = [(0.0, "g2_L200_only"), (0.25, "g2_fixArea_Fp_L150_S282"), (0.5, "g2_fixArea_Fp_L100_S564"),
             (0.75, "g2_fixArea_Fp_L50_S846"), (1.0, "g2_fixArea_Fp_L0_S1128")]
    s_au0 = [(0.0, "g2_L200_only"), (0.25, "g2_fixArea_U0_L150_S282"), (0.5, "g2_fixArea_U0_L100_S564"),
             (0.75, "g2_fixArea_U0_L50_S846")]
    for lab, arr, col in [
        ("Fixed count/F_peak (N=400)", s_fp, "#dc2626"),
        ("Fixed area, fixed F_peak", s_afp, "#2563eb"),
        ("Fixed area, fixed U_0", s_au0, "#059669"),
    ]:
        pts = [(tx(xs), ty(RUNS[t]["summary"]["jc_vc1"]["mean"])) for xs, t in arr]
        svg.polyline(pts, color=col, w=2.2)
        for px, py in pts: svg.circle(px, py, 3.8, fill=col)
    for k, (lab, col) in enumerate([
        ("Fixed area, fixed U_0 (3.89x at 0.75)", "#059669"),
        ("Fixed area, fixed F_peak (1.47x at 1.0)", "#2563eb"),
        ("Fixed count/F_peak (large wins)", "#dc2626"),
    ]):
        ly = y0 + 18 + k * 15
        svg.line(x0 + 12, ly, x0 + 28, ly, color=col, w=2.2)
        svg.text(x0 + 33, ly + 3.5, lab, size=9.5, anchor="start")

    # Panel B: Log-log density scaling J_c ~ n_p^alpha
    x1, y1, pw1, ph1 = 480, 58, 335, 275
    tx1, ty1 = draw_axes(svg, x1, y1, pw1, ph1, 40, 1200, 0.012, 0.20,
                         [50, 100, 200, 500, 1000], [0.02, 0.04, 0.08, 0.16],
                         "Pin count n_p (L = 10)", "J_c (v_c = 0.01)", xfmt="{:.0f}", yfmt="{:.2f}", logx=True, logy=True)
    svg.text(x1 + pw1 / 2, y1 - 8, "(b) Density Scaling J_c ~ n_p^alpha (alpha = 0.42–0.48)", size=11.5, weight="bold")
    L_pts = [(nl, (RUNS["g2_L200_only"] if nl == 200 else RUNS[f"g2_Lonly_nl{nl}"])["summary"]["jc_vc1"]["mean"]) for nl in [50, 100, 200, 300, 400, 500, 700, 1000]]
    p = [(tx1(x), ty1(y)) for x, y in L_pts]
    svg.polyline(p, color="#111827", w=2.2)
    for px, py in p: svg.circle(px, py, 3.6, fill="#111827")
    for A, col in [(15, "#0284c7"), (23, "#2563eb"), (31, "#7c3aed"), (45, "#dc2626")]:
        sp = [(ns, RUNS[f"g2_Sonly_ns{ns}_A{A}"]["summary"]["jc_vc1"]["mean"]) for ns in [100, 200, 300, 500, 800]]
        pp = [(tx1(x), ty1(y)) for x, y in sp]
        svg.polyline(pp, color=col, w=1.9, dash="4,2")
        for px, py in pp: svg.circle(px, py, 3.2, fill=col)
    for k, (lab, col, dash) in enumerate([
        ("Large only (alpha=0.463)", "#111827", None),
        ("Small A=0.45 (0.479)", "#dc2626", "4,2"),
        ("Small A=0.31 (0.452)", "#7c3aed", "4,2"),
        ("Small A=0.23 (0.423)", "#2563eb", "4,2"),
        ("Small A=0.15 (0.457)", "#0284c7", "4,2"),
    ]):
        ly = y1 + 16 + k * 14
        svg.line(x1 + 12, ly, x1 + 28, ly, color=col, w=2.0, dash=dash)
        svg.text(x1 + 33, ly + 3.5, lab, size=9.2, anchor="start")
    svg.save("fig3_budgets_and_scaling.svg")


def fig4_field_and_fss():
    svg = SVG(840, 390, "Magnetic-Field Sweep, High-Field Boost & Finite-Size Convergence")
    x0, y0, pw, ph = 66, 58, 395, 275
    tx, ty = draw_axes(svg, x0, y0, pw, ph, 0.2, 2.7, 0.02, 0.20,
                       [0.25, 0.5, 1.0, 1.5, 2.0, 2.5], [0.02, 0.06, 0.10, 0.14, 0.18],
                       "Vortex density B = n / L^2 (lambda = 1)", "J_c (v_c = 0.01)", xfmt="{:.2f}", yfmt="{:.2f}")
    svg.text(x0 + pw / 2, y0 - 8, "(a) J_c(B) Decay & Mixed-Pinning Boost", size=12, weight="bold")
    ns_B = [25, 50, 75, 100, 144, 196, 256]
    for lab, col, fn in [
        ("Large only (beta=0.567)", "#111827", lambda n: "g2_L200_only" if n == 100 else f"g3_B_n{n}_L200"),
        ("Mixed A=0.23 (beta=0.527)", "#2563eb", lambda n: "g2_mix_ns300_A23" if n == 100 else f"g3_B_n{n}_mix_A23"),
        ("Mixed A=0.31 (beta=0.513)", "#dc2626", lambda n: "g2_mix_ns300_A31" if n == 100 else f"g3_B_n{n}_mix_A31"),
    ]:
        pts = [(tx(n / 100.0), ty(RUNS[fn(n)]["summary"]["jc_vc1"]["mean"])) for n in ns_B]
        svg.polyline(pts, color=col, w=2.2)
        for px, py in pts: svg.circle(px, py, 3.8, fill=col)
    for k, (lab, col) in enumerate([
        ("Mixed +300 small A=0.31 (1.48x->1.67x)", "#dc2626"),
        ("Mixed +300 small A=0.23 (1.27x->1.38x)", "#2563eb"),
        ("Large only (n_L=200)", "#111827"),
    ]):
        ly = y0 + 18 + k * 15
        svg.line(x0 + 120, ly, x0 + 136, ly, color=col, w=2.2)
        svg.text(x0 + 141, ly + 3.5, lab, size=9.2, anchor="start")

    # Panel B: Finite-size scaling L = 10, 14, 20
    x1, y1, pw1, ph1 = 525, 58, 290, 275
    tx1, ty1 = draw_axes(svg, x1, y1, pw1, ph1, 8.5, 21.5, 0.03, 0.088,
                         [10, 14, 20], [0.03, 0.04, 0.05, 0.06, 0.07, 0.08],
                         "Box size L (n = L^2, n_v = 1.0)", "J_c", xfmt="{:.0f}", yfmt="{:.2f}")
    svg.text(x1 + pw1 / 2, y1 - 8, "(b) Finite-Size Convergence (L = 10, 14, 20)", size=12, weight="bold")
    for lab, tags, key, col, dash in [
        ("sh=3 vc=0.01", ["g2_mix_ns300_A23", "g3_fs_L14_sh3", "g3_fs_L20_sh3"], "jc_vc1", "#dc2626", None),
        ("sh=0 vc=0.01", ["g2_L200_only", "g3_fs_L14_sh0", "g3_fs_L20_sh0"], "jc_vc1", "#2563eb", None),
        ("sh=3 vc=0.001", ["g2_mix_ns300_A23", "g3_fs_L14_sh3", "g3_fs_L20_sh3"], "jc_vc3", "#dc2626", "4,3"),
        ("sh=0 vc=0.001", ["g2_L200_only", "g3_fs_L14_sh0", "g3_fs_L20_sh0"], "jc_vc3", "#2563eb", "4,3"),
    ]:
        pts = [(tx1(L), ty1(RUNS[t]["summary"][key]["mean"])) for L, t in zip([10, 14, 20], tags)]
        svg.polyline(pts, color=col, w=2.0, dash=dash)
        for L, t in zip([10, 14, 20], tags):
            m = RUNS[t]["summary"][key]["mean"]; se = RUNS[t]["summary"][key]["se"]
            svg.line(tx1(L), ty1(m - se), tx1(L), ty1(m + se), color=col, w=1.2)
            svg.circle(tx1(L), ty1(m), 3.6, fill=col)
    for k, (lab, col, dash) in enumerate([
        ("sh=3 (A=0.23) vc=0.01", "#dc2626", None),
        ("sh=0 (large) vc=0.01", "#2563eb", None),
        ("sh=3 (A=0.23) vc=0.001", "#dc2626", "4,3"),
        ("sh=0 (large) vc=0.001", "#2563eb", "4,3"),
    ]):
        ly = y1 + 14 + k * 14
        svg.line(x1 + 12, ly, x1 + 28, ly, color=col, w=2.0, dash=dash)
        svg.text(x1 + 33, ly + 3.5, lab, size=9.2, anchor="start")
    svg.save("fig4_field_and_fss.svg")


if __name__ == "__main__":
    fig1_audit_ablation()
    fig2_quadrature_law()
    fig3_budgets_and_scaling()
    fig4_field_and_fss()
    print("Generated 4 SVG figures in", FIG_DIR)
