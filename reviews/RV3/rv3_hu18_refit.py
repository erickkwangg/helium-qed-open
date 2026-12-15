#!/usr/bin/env python3
"""RV3 item 2: HU18's two extrapolations, re-fitted from the data points of its own figures.

HU18 (Huang et al. 2018, arXiv:1710.08659v1) gets its frequency by two linear extrapolations: to
zero light power at each of five pressures (its Fig. 3, file fig_3.eps), then to zero pressure (its
Fig. 4, file fig_4.eps).  Its error budget has one line for both: "Statistical uncertainty 12.8 kHz".
The arXiv source holds both figures as vector graphics (OriginLab EPS), so the plotted points, their
error bars and the fitted lines can be read exactly: one drawing unit is 0.24 kHz in Fig. 3 and
0.11 kHz in Fig. 4.  No digitizing by eye is involved.

What is done (everything is an estimate; uncertainties are 1 sigma from weighted least squares,
taking the plotted error bars as 1 sigma):
 1. read the points, bars and lines; check the read-out against numbers printed in the paper;
 2. refit each power extrapolation and compare with the paper's line and with the bar the paper
    carries into Fig. 4;
 3. refit the pressure extrapolation, from the paper's own five points and from my intercepts;
 4. fit all 20 points at once with several models, to see how far the result depends on the model;
 5. compare with the printed result, 594 414 291 803(13) kHz.

Usage:
   python reviews/RV3/rv3_hu18_refit.py                 # the fits, from rv3_hu18_figdata.json
   python -I reviews/RV3/rv3_hu18_refit.py --extract DIR   # first re-read DIR/fig_3.eps and DIR/fig_4.eps
                                                           # (DIR = the unpacked arXiv source, untrusted data)
Output: rv3_hu18_refit_output.txt, rv3_hu18_refit.json  (and rv3_hu18_figdata.json with --extract)
"""
import json
import math
import pathlib
import re
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
F0_KHZ = 594414291780.0          # the offset printed inside both figures: "f0 = 594 414 291 780 kHz"
SOD_KHZ = 7.2                    # second-order Doppler correction, HU18 text: "7.2(10) kHz"
PUBLISHED_KHZ = (594414291803.0, 13.0)
lines = []


def out(s=""):
    lines.append(s)
    print(s)


# ------------------------------------------------------------------ reading the vector figures
def _body(path):
    text = pathlib.Path(path).read_text(encoding="latin-1").split("\n")
    last_font = max(i for i, l in enumerate(text) if l.startswith("%%EndFont"))
    return [l.strip() for l in text[last_font + 1:]]


def _segments(block):
    """All straight two-point segments 'x0 y0 m' + 'x1 y1 l' in a list of lines."""
    segs = []
    for a, b in zip(block, block[1:]):
        ma = re.fullmatch(r"(-?\d+) (-?\d+) m", a)
        mb = re.fullmatch(r"(-?\d+) (-?\d+) l", b)
        if ma and mb:
            segs.append(tuple(int(v) for v in ma.groups() + mb.groups()))
    return segs


def read_figure(path):
    body = _body(path)
    first_block = next(i for i, l in enumerate(body) if l.startswith("pathproc"))
    head, data = body[:first_block], body[first_block:]

    # axes: the first long horizontal segment is the bottom axis, the first long vertical one the left axis
    segs = _segments(head)
    bottom = next(s for s in segs if s[1] == s[3] and abs(s[2] - s[0]) > 1000)
    left = next(s for s in segs if s[0] == s[2] and abs(s[3] - s[1]) > 1000)
    y_bottom, x_left = bottom[1], left[0]
    xt = sorted({s[0] for s in segs if s[0] == s[2] and s[1] == y_bottom and abs(s[3] - s[1]) == 34})
    yt = sorted({s[1] for s in segs if s[1] == s[3] and s[0] == x_left and abs(s[2] - s[0]) == 34}, reverse=True)
    # numeric labels
    xl, yl = [], []
    for a, b in zip(head, head[1:]):
        m = re.match(r"/\S+ \d+ self (-?\d+) (-?\d+) m", a)
        t = re.match(r"\((-?\d+)\)", b)
        if not (m and t):
            continue
        tx, ty = int(m.group(1)), -int(m.group(2))
        if (tx, ty) == (0, 0):
            continue                                    # pieces of the rotated axis title
        if ty > y_bottom + 60:                          # the row of labels under the axis
            xl.append((tx, int(t.group(1))))
        elif tx < x_left:
            yl.append((ty, int(t.group(1))))
    xv = [v for _, v in sorted(xl)]
    yv = [v for _, v in sorted(yl, reverse=True)]
    assert len(xv) == len(xt) and len(yv) == len(yt), (xv, xt, yv, yt)
    ax, bx = np.polyfit(xt, xv, 1)
    ay, by = np.polyfit(yt, yv, 1)
    assert max(abs(np.polyval([ax, bx], xt) - xv)) < 0.6 * abs(ax)        # ticks sit on whole drawing units
    assert max(abs(np.polyval([ay, by], yt) - yv)) < 0.6 * abs(ay)

    # blocks of the data part
    blocks, cur = [], []
    for l in data:
        if l.startswith("pathproc"):
            if cur:
                blocks.append(cur)
            cur = []
        else:
            cur.append(l)
    blocks.append(cur)

    series, fit_lines, markers = [], [], []
    for blk in blocks:
        # markers (for a cross-check of the point positions)
        for l in blk:
            m = re.fullmatch(r"(-?\d+) (-?\d+) 36 36 rectfill", l)
            if m:
                markers.append((int(m.group(1)) + 18, int(m.group(2)) + 18))
            m = re.fullmatch(r"(-?\d+) (-?\d+) 2[01] 0 360\s+a", l)
            if m:
                markers.append((int(m.group(1)), int(m.group(2))))
        poly = []
        for l in blk + ["end"]:
            m = re.fullmatch(r"(-?\d+) (-?\d+) ([ml])", l)
            if m and (m.group(3) == "l" or not poly):
                poly.append((int(m.group(1)), int(m.group(2))))
                continue
            if m:                                           # a new 'm' closes the previous path
                poly = [(int(m.group(1)), int(m.group(2)))]
                continue
            if l == "cp" and 3 <= len(poly) <= 4:
                markers.append((sum(p[0] for p in poly) / len(poly), sum(p[1] for p in poly) / len(poly)))
            poly = []
        # error-bar caps: horizontal segments of length 34; two per point
        caps = {}
        for x0, y0, x1, y1 in _segments(blk):
            if y0 == y1 and x1 - x0 == 34:
                caps.setdefault(x0 + 17, []).append(y0)
        if caps and all(len(v) == 2 for v in caps.values()):
            pts = []
            for xc in sorted(caps):
                ya, yb = caps[xc]
                pts.append((xc, (ya + yb) / 2, abs(ya - yb) / 2))
            series.append(pts)
        # fitted lines: long polylines
        coords = [(int(m.group(1)), int(m.group(2))) for l in blk for m in [re.fullmatch(r"(-?\d+) (-?\d+) [ml]", l)] if m]
        if len(coords) > 200 and not caps:
            p0, p1 = min(coords), max(coords)
            fit_lines.append((p0, p1))

    def X(v):
        return ax * v + bx

    def Y(v):
        return ay * v + by

    res = {"file": pathlib.Path(path).name, "x_per_unit": ax, "y_per_unit": abs(ay), "series": [], "lines": []}
    for pts in series:
        for xc, yc, _ in pts:                              # every point has a marker drawn at its centre
            assert min(math.hypot(xc - mx, yc - my) for mx, my in markers) < 4.0, (xc, yc)
        res["series"].append([[X(xc), Y(yc), abs(ay) * e] for xc, yc, e in pts])
    for (xa, ya), (xb, yb) in fit_lines:
        slope = (Y(yb) - Y(ya)) / (X(xb) - X(xa))
        res["lines"].append({"intercept": Y(ya) - slope * X(xa), "slope": slope})
    return res


def read_spectrum(path):
    """The spectrum of HU18's Fig. 2 (file Fig_2.eps): 50 points and the paper's fitted curve at the same abscissas.
    x in the units of the figure's frequency axis (MHz); y in drawing units, signal upward."""
    body = _body(path)
    first_block = next(i for i, l in enumerate(body) if l.startswith("pathproc"))
    head, data = body[:first_block], body[first_block:]
    segs = _segments(head)
    y_axis = max(s[1] for s in segs if s[1] == s[3] and abs(s[2] - s[0]) > 1000)        # bottom of the main panel
    xt = sorted({s[0] for s in segs if s[0] == s[2] and s[1] == y_axis and abs(s[3] - s[1]) == 34})
    xl = []
    for a, b in zip(body, body[1:]):                       # these labels are drawn after the residual panel
        m = re.match(r"/\S+ \d+ self (-?\d+) (-?\d+) m", a)
        t = re.fullmatch(r"\((-?\d+)\)\[[\d ]+\] xs", b)
        if m and t and -int(m.group(2)) > y_axis + 300:                                 # the frequency labels, below both panels
            xl.append((int(m.group(1)), int(t.group(1))))
    xv = [v for _, v in sorted(xl)]
    assert len(xv) == len(xt) == 7, (xv, xt)
    ax, bx = np.polyfit(xt, xv, 1)
    assert max(abs(np.polyval([ax, bx], xt) - xv)) < 0.6 * abs(ax)
    blocks, cur = [], []
    for l in data:
        if l.startswith("pathproc"):
            if cur:
                blocks.append(cur)
            cur = []
        else:
            cur.append(l)
    blocks.append(cur)
    pts = [(int(m.group(1)), int(m.group(2))) for l in blocks[0] for m in [re.fullmatch(r"(-?\d+) (-?\d+) 14 0 360\s+a", l)] if m]
    curve = [(int(m.group(1)), int(m.group(2))) for l in blocks[1] for m in [re.fullmatch(r"(-?\d+) (-?\d+) [ml]", l)] if m]
    assert len(pts) == 50 and len(curve) == 50
    return {"file": pathlib.Path(path).name, "x_per_unit": ax,
            "points": [[ax * x + bx, float(y_axis - y)] for x, y in pts],
            "paper_curve": [[ax * x + bx, float(y_axis - y)] for x, y in curve]}


def extract(directory):
    d = pathlib.Path(directory)
    data = {"_source": "arXiv:1710.08659v1, files fig_3.eps (power) and fig_4.eps (pressure); "
                       "x in W or mTorr, y = f - f0 in kHz with f0 = 594 414 291 780 kHz, third number = half error bar; "
                       "fig_5.eps: line width (MHz) against pressure; Fig_2.eps: one spectrum (15 W, 142.5 mTorr), signal in drawing units",
            "fig3_power": read_figure(d / "fig_3.eps"), "fig4_pressure": read_figure(d / "fig_4.eps"),
            "fig5_width": read_figure(d / "fig_5.eps"), "fig2_spectrum": read_spectrum(d / "Fig_2.eps")}
    (HERE / "rv3_hu18_figdata.json").write_text(json.dumps(data, indent=1))
    return data


# ------------------------------------------------------------------ weighted least squares
def wls(columns, y, u):
    """Weighted least squares.  columns: list of arrays (the design matrix).  Returns parameters,
    their covariance (from the error bars as given, not rescaled) and chi^2."""
    A = np.array(columns, dtype=float).T
    w = 1.0 / np.asarray(u, dtype=float)
    Aw, yw = A * w[:, None], np.asarray(y, dtype=float) * w
    cov = np.linalg.inv(Aw.T @ Aw)
    par = cov @ (Aw.T @ yw)
    chi2 = float(((Aw @ par - yw) ** 2).sum())
    return par, cov, chi2


def line_fit(x, y, u):
    x = np.asarray(x, dtype=float)
    par, cov, chi2 = wls([np.ones_like(x), x], y, u)
    return par[0], math.sqrt(cov[0, 0]), par[1], math.sqrt(cov[1, 1]), chi2


if "--extract" in sys.argv:
    DATA = extract(sys.argv[sys.argv.index("--extract") + 1])
else:
    DATA = json.loads((HERE / "rv3_hu18_figdata.json").read_text())

F3, F4 = DATA["fig3_power"], DATA["fig4_pressure"]
P4 = np.array(F4["series"][0])                                  # pressure (mTorr), f - f0 (kHz), bar (kHz)
order = np.argsort(P4[:, 0])
P4 = P4[order]
# Fig. 3 draws the five series in order of pressure: its lines end, at zero power, on the Fig. 4 points
S3 = [np.array(s) for s in F3["series"]]
L3 = F3["lines"]
assert len(S3) == 5 and len(L3) == 5 and len(P4) == 5

out("RV3 item 2: HU18's extrapolations re-fitted from the points of its own figures (kHz; estimates)")
out("=" * 96)
out(f"Source: {DATA['_source'].split(';')[0]}.  Resolution of the read-out: "
    f"{F3['y_per_unit']:.3f} kHz per drawing unit in Fig. 3, {F4['y_per_unit']:.3f} in Fig. 4.")
out("y is f - f0 with f0 = 594 414 291 780 kHz, as printed in both figures.")

# ------------------------------------------------------------------ 1. read-out checks
out("")
out("1. Read-out, checked against numbers printed in the paper")
out(f"   pressures (mTorr): {', '.join(f'{p:.1f}' for p in P4[:, 0])}   "
    "[text: 'five different pressures from 28 to 192 mTorr'; caption of its Fig. 2: 142.5 mTorr]")
allP = np.concatenate([s[:, 0] for s in S3])
out(f"   powers (W): {allP.min():.1f} to {allP.max():.1f}, {len(allP)} points in series of "
    f"{', '.join(str(len(s)) for s in S3)}   [text: 'from 8 to 16 W']")
slopes_paper = [l["slope"] for l in L3]
out(f"   slopes of the paper's five lines (kHz/W): {', '.join(f'{s:+.1f}' for s in slopes_paper)}   "
    "[text: 'from 20.6(2.2) kHz/W to 15.9(1.5) kHz/W']")
d34 = [l["intercept"] - p for l, p in zip(L3, P4[:, 1])]
out(f"   zero-power end of each Fig. 3 line minus the Fig. 4 point (kHz): {', '.join(f'{d:+.2f}' for d in d34)}")
assert max(abs(d) for d in d34) < 1.0
assert abs(P4[0, 0] - 28) < 0.5 and abs(P4[-1, 0] - 192) < 0.5 and abs(P4[3, 0] - 142.5) < 0.3
assert abs(min(abs(v) for v in slopes_paper) - 15.9) < 0.1 and abs(max(abs(v) for v in slopes_paper) - 20.6) < 0.2
out("   The text says the slope falls from 20.6 to 15.9 kHz/W 'as pressure increases'.  In the figure it is 15.9 at")
out("   52 mTorr and 20.7 at 192 mTorr: the two numbers are right, their order is not.")

# ------------------------------------------------------------------ 2. the five power extrapolations
out("")
out("2. Extrapolation to zero power at each pressure: weighted straight line through the plotted points")
out("   p (mTorr)  n  power range   intercept, mine   paper's line / bar   my u over the bar   slope, mine (kHz/W)   chi2/dof")
MINE = []
for s, l, p4 in zip(S3, L3, P4):
    c, uc, sl, usl, chi2 = line_fit(s[:, 0], s[:, 1], s[:, 2])
    MINE.append((c, uc, sl, usl, chi2, len(s) - 2))
    out(f"   {p4[0]:8.1f}  {len(s)}  {s[:, 0].min():4.1f}-{s[:, 0].max():4.1f} W   {c:+7.1f} ({uc:4.1f})     "
        f"{l['intercept']:+7.1f} / {p4[2]:4.1f}        {uc / p4[2]:4.2f}            {sl:+6.1f} ({usl:3.1f})        {chi2:4.2f}/{len(s) - 2}")
MINE = np.array(MINE)
ratio = MINE[:, 1] / P4[:, 2]
chi_tot, dof_tot = MINE[:, 4].sum(), int(MINE[:, 5].sum())
d_int = max(abs(MINE[:, 0] - [l["intercept"] for l in L3]))
d_slope = max(abs(MINE[:, 2] - slopes_paper))
out(f"   My lines are the paper's lines: intercepts agree to {d_int:.1f} kHz, slopes to {d_slope:.2f} kHz/W.  My slope uncertainties")
out(f"   at 52 and 192 mTorr, {MINE[1, 3]:.1f} and {MINE[4, 3]:.1f}, are the two the paper prints (1.5 and 2.2).  So the paper fitted as I do:")
out("   weights from the plotted bars, parameter errors not rescaled.")
out(f"   The same fits give the intercepts an uncertainty of {MINE[:, 1].min():.0f} to {MINE[:, 1].max():.0f} kHz.  The bars the paper carries into Fig. 4")
out(f"   are {P4[:, 2].min():.1f} to {P4[:, 2].max():.1f} kHz: smaller by a factor {ratio.min():.2f} to {ratio.max():.2f}.  I could not find what they are.")
out("   (The extrapolation runs from 8-17 W down to 0, about twice the span of the data, so an intercept is")
out("   much less certain than a point.)")
out(f"   Sum of chi2: {chi_tot:.2f} for {dof_tot} degrees of freedom.  The points lie closer to the lines than their bars say.")
LS = np.concatenate([m[2] * s_[:, 0] for m, s_ in zip(MINE, S3)])          # light shift at each measured point, kHz
out(f"   Size of the corrections: the light shift at the measured powers is {LS.max():.0f} to {LS.min():.0f} kHz;")

# ------------------------------------------------------------------ 3. the pressure extrapolation
out("")
out("3. Extrapolation to zero pressure: weighted straight line")
c_a, u_a, s_a, us_a, chi_a = line_fit(P4[:, 0], P4[:, 1], P4[:, 2])
line4 = F4["lines"][0]
out(f"   (a) the paper's five points with the paper's bars:   f - f0 = {c_a:+6.1f} ({u_a:4.1f}),  slope {s_a:.3f} ({us_a:.3f}) kHz/mTorr,"
    f"  chi2 = {chi_a:.2f}/3")
out(f"       the line drawn in Fig. 4: {line4['intercept']:+.1f}, slope {line4['slope']:.3f};  the paper prints the slope as 927(92) kHz/Torr")
c_b, u_b, s_b, us_b, chi_b = line_fit(P4[:, 0], MINE[:, 0], MINE[:, 1])
out(f"   (b) my intercepts with their propagated uncertainties: f - f0 = {c_b:+6.1f} ({u_b:4.1f}),  slope {s_b:.3f} ({us_b:.3f}) kHz/mTorr,"
    f"  chi2 = {chi_b:.2f}/3")
assert abs(s_a - 0.927) < 0.002 and abs(us_a - 0.092) < 0.002
out(f"   Size of the corrections: the pressure shift at the five pressures is +{s_a * P4[0, 0]:.0f} to +{s_a * P4[-1, 0]:.0f} kHz.")
out("   Fit (a) is the paper's fit: slope and slope uncertainty are the printed 927(92).  Its intercept uncertainty is")
out(f"   {u_a:.1f} kHz.  The paper prints 12.8 kHz as its statistical uncertainty; I could not reproduce that number.")
out(f"   With the intercept uncertainties that the plotted bars imply, fit (b), it is {u_b:.1f} kHz.")

# ------------------------------------------------------------------ 4. all 20 points at once
out("")
out("4. All 20 points in one fit (P = power in W, p = pressure in mTorr); F is f - f0 at P = 0 and p = 0")
Pw = np.concatenate([s[:, 0] for s in S3])
pr = np.concatenate([np.full(len(s), p4[0]) for s, p4 in zip(S3, P4)])
yy = np.concatenate([s[:, 1] for s in S3])
uu = np.concatenate([s[:, 2] for s in S3])
one = np.ones_like(Pw)
ind = [np.concatenate([np.full(len(s), 1.0 if j == k else 0.0) for j, s in enumerate(S3)]) for k in range(5)]
per_series = [i * Pw for i in ind]
MODELS = {
    "C  F + a p + b_k P            a light-shift slope per pressure (the paper's procedure)": [one, pr] + per_series,
    "C1 model C + c P^2            one curvature in power": [one, pr] + per_series + [Pw**2],
    "C2 model C + d p^2            one curvature in pressure": [one, pr] + per_series + [pr**2],
    "A  F + a p + b P              one light-shift slope for all pressures": [one, pr, Pw],
    "B  F + a p + (b0 + b1 p) P    slope linear in pressure": [one, pr, Pw, pr * Pw],
}
GLOBAL = {}
for name, cols in MODELS.items():
    key = name.split()[0]
    par, cov, chi2 = wls(cols, yy, uu)
    dof = len(yy) - len(cols)
    GLOBAL[key] = {"F": float(par[0]), "u_F": float(math.sqrt(cov[0, 0])), "chi2": chi2, "dof": dof,
                   "a_kHz_per_mTorr": float(par[1]), "u_a": float(math.sqrt(cov[1, 1]))}
    extra = ""
    if key == "C1":
        GLOBAL[key].update(c=float(par[-1]), u_c=float(math.sqrt(cov[-1, -1])))
        extra = f"   c = {par[-1]:+.2f} ({math.sqrt(cov[-1, -1]):.2f}) kHz/W^2"
    if key == "C2":
        GLOBAL[key].update(d=float(par[-1]), u_d=float(math.sqrt(cov[-1, -1])))
        extra = f"   d = {1e3 * par[-1]:+.2f} ({1e3 * math.sqrt(cov[-1, -1]):.2f}) Hz/mTorr^2"
    out(f"   {name}:")
    out(f"        F = {par[0]:+7.1f} ({math.sqrt(cov[0, 0]):5.1f}),  a = {par[1]:.3f} ({math.sqrt(cov[1, 1]):.3f}) kHz/mTorr,  chi2 = {chi2:5.2f}/{dof}{extra}")
gC, gC1, gC2 = GLOBAL["C"], GLOBAL["C1"], GLOBAL["C2"]
birge = math.sqrt(gC["chi2"] / gC["dof"])
out(f"   Model C fits well, better than the bars require: chi2/dof = {gC['chi2'] / gC['dof']:.2f}.  Rescaled to the observed scatter,")
out(f"   its uncertainty would be {birge:.2f} x {gC['u_F']:.1f} = {birge * gC['u_F']:.1f} kHz.  So the statistical uncertainty of F is between "
    f"{birge * gC['u_F']:.0f} and {gC['u_F']:.0f} kHz.")
out("   Models A and B are rejected by the data (chi2 of 68-69): the light-shift slope differs from one pressure to the")
out("   next by more than a smooth law allows.  A light shift per watt should not depend on pressure at all; a slope")
out("   that changes from series to series is what a drifting power calibration would do, and it does not move the")
out("   intercepts.  Fitting a slope per series, as the paper does, is the right choice.")
out(f"   Curvature in power (C1): c = {gC1['c']:+.2f} ({gC1['u_c']:.2f}) kHz/W^2, {abs(gC1['c']) / gC1['u_c']:.1f} sigma from zero; F moves by {gC1['F'] - gC['F']:+.0f} kHz and its")
out(f"   uncertainty grows to {gC1['u_F']:.0f} kHz.  Curvature in pressure (C2): {abs(gC2['d']) / gC2['u_d']:.1f} sigma from zero; F moves by {gC2['F'] - gC['F']:+.0f} kHz,")
out(f"   uncertainty {gC2['u_F']:.0f} kHz.  The data neither show a curvature nor exclude one of the size that would matter:")
out("   they start at 8 W and at 28 mTorr.  Linearity rests on physics, not on these data: a light shift of 0.3 MHz on a")
out("   line 11 MHz wide, and binary collisions below 0.2 Torr.  Both are good grounds.")

# ------------------------------------------------------------------ 5. comparison with the printed result
out("")
out("5. Comparison with the printed result")
pub = PUBLISHED_KHZ[0] - F0_KHZ - SOD_KHZ
out(f"   printed: 594 414 291 803(13) kHz, which includes +{SOD_KHZ} kHz for the second-order Doppler effect;")
out(f"   before that correction, f - f0 = {pub:+.1f}.")
out(f"   my refit of the paper's last step (3a):        {c_a:+6.1f} ({u_a:4.1f})   minus printed: {c_a - pub:+5.1f}")
out(f"   my two-step refit, errors propagated (3b):     {c_b:+6.1f} ({u_b:4.1f})   minus printed: {c_b - pub:+5.1f}")
out(f"   one fit of all 20 points (4C):                 {gC['F']:+6.1f} ({gC['u_F']:4.1f})   minus printed: {gC['F'] - pub:+5.1f}")
dmax = max(abs(c_a - pub), abs(c_b - pub), abs(gC["F"] - pub))
out(f"   The central value is reproduced to {dmax:.1f} kHz.  (3b) and (4C) are the same fit done two ways.")
out(f"   The printed 13 kHz lies inside the range {birge * gC['u_F']:.0f}-{gC['u_F']:.0f} kHz found here.  HU18's number and its error bar stand,")
out("   as far as the two extrapolations go.")
need = 1e3 * float(json.loads((HERE / "rv3_anchors.json").read_text())["anchors"]["C25 (direct, QDT extrapolation)"]["x_HU18"][0])
out(f"   The 3D conflict would need HU18 to be {need:.0f} kHz too low: {need / 13:.1f} printed sigma, {need / gC['u_F']:.1f} sigma with {gC['u_F']:.1f} kHz.")
out(f"   The one curvature that the data hint at (C1, {abs(gC1['c']) / gC1['u_c']:.1f} sigma) would move HU18 {'down' if gC1['F'] < gC['F'] else 'up'} by {abs(gC1['F'] - gC['F']):.0f} kHz: "
    f"{'the wrong way' if gC1['F'] < gC['F'] else 'the way the conflict asks'}.")

# ------------------------------------------------------------------ 6. is the light shift linear?  a test by the line width
out("")
out("6. Can the light shift be curved between 0 and 8 W?  A test with the line widths (HU18's Figs. 2 and 5)")
out("   The only mechanism I know that bends a light shift at these powers is saturation: where the light is strongest")
out("   the atoms are used up, so the strongly shifted atoms count less as the power grows.  Saturation also widens the")
out("   line.  So the width at high power, against the width at zero power, bounds the bending.")


def lorentz_fit(x, y):
    """Least-squares fit of A (w/2)^2 / ((x-x0)^2 + (w/2)^2) + c0 + c1 x (the paper's line shape).  Damped Gauss-Newton."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    th = np.array([y.max() - y.min(), x[np.argmax(y)], 15.0, y.min(), 0.0])

    def model(t):
        return t[0] * (t[2] / 2) ** 2 / ((x - t[1]) ** 2 + (t[2] / 2) ** 2) + t[3] + t[4] * x

    lam = 1e-3
    cost = ((model(th) - y) ** 2).sum()
    for _ in range(200):
        J = np.empty((len(x), 5))
        for k in range(5):
            h = 1e-6 * max(1.0, abs(th[k]))
            tp, tm = th.copy(), th.copy()
            tp[k] += h
            tm[k] -= h
            J[:, k] = (model(tp) - model(tm)) / (2 * h)
        r = y - model(th)
        H = J.T @ J
        step = np.linalg.solve(H + lam * np.diag(np.diag(H)), J.T @ r)
        new_cost = ((model(th + step) - y) ** 2).sum()
        if new_cost < cost:
            done = cost - new_cost < 1e-14 * cost
            th, cost, lam = th + step, new_cost, lam / 3
            if done:
                break
        else:
            lam *= 5
    cov = np.linalg.inv(J.T @ J) * cost / (len(x) - 5)
    return th, np.sqrt(np.diag(cov))


SP = np.array(DATA["fig2_spectrum"]["points"])
CU = np.array(DATA["fig2_spectrum"]["paper_curve"])
th_d, u_d = lorentz_fit(SP[:, 0], SP[:, 1])
th_c, _ = lorentz_fit(CU[:, 0], CU[:, 1])
W5 = np.array(DATA["fig5_width"]["series"][0])
W5 = W5[np.argsort(W5[:, 0])]
l5 = DATA["fig5_width"]["lines"][0]
c5, u5, s5, us5, chi5 = line_fit(W5[:, 0], W5[:, 1], W5[:, 2])
c5u, _, s5u, _, _ = line_fit(W5[:, 0], W5[:, 1], np.ones(5))
w0_142 = float(W5[3, 1])
out(f"   Fig. 5, widths at zero power (MHz): {', '.join(f'{v:.2f}' for v in W5[:, 1])} at the five pressures;")
out(f"      its line: {l5['intercept']:.2f} + {1e3 * l5['slope']:.1f} p/Torr.  My fits: unweighted {c5u:.2f} + {1e3 * s5u:.1f} p/Torr; weighted {c5:.2f} + {1e3 * s5:.1f} p/Torr (chi2 {chi5:.0f}/3).")
out(f"      The paper prints 11.21(12) MHz for zero pressure; the line in its own figure gives {l5['intercept']:.2f}.  (A side remark;")
out("      it does not touch the frequency.)")
out(f"   Fig. 2, one spectrum at 15 W and 142.5 mTorr, 50 points: my Lorentzian fit gives a width of {abs(th_d[2]):.2f} ({u_d[2]:.2f}) MHz")
out(f"      on the figure's frequency axis; the paper's own curve has {abs(th_c[2]):.2f}.  (The axis must be the atomic frequency:")
out("      read as laser frequency the width would be twice the Fig. 5 value.)")
broad = abs(th_d[2]) - w0_142
u_broad = math.hypot(u_d[2], float(W5[3, 2]))
out(f"   Width at 15 W minus width at zero power, same pressure: {abs(th_d[2]):.2f} - {w0_142:.2f} = {broad:+.2f} ({u_broad:.2f}) MHz, {100 * broad / w0_142:+.1f}%.")
out("   The line at 15 W is wider by half a MHz, no more.")


def sat_model(s15, form, gamma=w0_142, slope=18.3, powers=(8.0, 10.0, 12.0, 14.0, 16.0)):
    """Fitted centre (kHz) and width (MHz) of a two-photon line in a Gaussian beam with local saturation.

    Radial variable q = r^2/w^2.  Intensity ~ exp(-2q); two-photon saturation parameter s = s0 exp(-4q) with
    s0 = s15 (P/15)^2; light shift = -1.5 slope P exp(-2q) (so that the unsaturated line moves by -slope P);
    local signal g(s L): 'closed' s L / (1 + s L), 'open' 1 - exp(-s L), L a Lorentzian of width gamma.
    A model for an estimate: no transit dynamics, no standing-wave structure."""
    q = np.linspace(0.0, 7.0, 1401)
    det = np.linspace(-33.0, 33.0, 133)                    # MHz, the span of the paper's spectrum
    res = []
    for P in powers + (15.0,):
        s0 = s15 * (P / 15.0) ** 2
        shift = -1.5 * slope * 1e-3 * P * np.exp(-2 * q)   # MHz
        sig = np.empty_like(det)
        for i, d in enumerate(det):
            u = s0 * np.exp(-4 * q) * (gamma / 2) ** 2 / ((d - shift) ** 2 + (gamma / 2) ** 2)
            g = u / (1 + u) if form == "closed" else 1 - np.exp(-u)
            sig[i] = np.trapezoid(g, q)
        th, _ = lorentz_fit(det, sig / sig.max())
        res.append((P, 1e3 * th[1], abs(th[2])))
    res = np.array(res)
    fit = np.polyfit(res[:-1, 0], res[:-1, 1], 1)          # straight line through 8-16 W, as in the experiment
    return fit[1], fit[0], res[-1, 2] - gamma              # intercept error (kHz), apparent slope, broadening at 15 W (MHz)


out("   Model of a saturating two-photon line in a Gaussian beam (mine, an estimate; see the function sat_model):")
out("      s(15 W)    closed system: intercept error, broadening at 15 W     open system: intercept error, broadening at 15 W")
SAT = {}
S_GRID = (0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0)
e0, _, b0 = sat_model(1e-6, "closed")
assert abs(e0) < 0.5 and abs(b0) < 0.05                    # no saturation: no error, no broadening
for s15 in S_GRID:
    ec, _, bc = sat_model(s15, "closed")
    eo, _, bo = sat_model(s15, "open")
    SAT[str(s15)] = {"closed": [float(ec), float(bc)], "open": [float(eo), float(bo)]}
    out(f"      {s15:6.2f}        {ec:+8.1f} kHz    {bc:+6.2f} MHz ({100 * bc / w0_142:+5.1f}%)               {eo:+8.1f} kHz    {bo:+6.2f} MHz ({100 * bo / w0_142:+5.1f}%)")
out("   (negative intercept error: the straight line through 8-16 W ends below the true frequency, HU18 too low.)")
allowed = broad + 2 * u_broad
for form in ("closed", "open"):
    e = np.array([0.0] + [SAT[str(k)][form][0] for k in S_GRID])
    bq = np.array([0.0] + [SAT[str(k)][form][1] for k in S_GRID])
    e_obs = float(np.interp(broad, bq, e))
    e_allowed = float(np.interp(allowed, bq, e))
    SAT[form + "_error_at_observed_broadening_kHz"] = e_obs
    SAT[form + "_error_at_allowed_broadening_kHz"] = e_allowed
    if e.min() <= -need:
        b_need = float(np.interp(-need, e[::-1], bq[::-1]))
        txt = f"goes with a line {b_need:.0f} MHz ({100 * b_need / w0_142:.0f}%) wider at 15 W than at zero power"
    else:
        b_need = float(bq[-1])
        txt = (f"is not reached: at s = {S_GRID[-1]:.0f} the error is {e[-1]:+.0f} kHz and the line is {bq[-1]:.0f} MHz "
               f"({100 * bq[-1] / w0_142:.0f}%) wider")
    SAT[form + "_broadening_for_conflict_MHz"] = b_need
    out(f"   {form:6s} system: the observed broadening, {broad:.2f} MHz, goes with an intercept error of {e_obs:+.1f} kHz;"
        f" {allowed:.2f} MHz (plus twice its error) with {e_allowed:+.1f} kHz.")
    out(f"            An intercept {need:.0f} kHz too low {txt}.")
out(f"   Reading: saturation strong enough to make HU18 {need:.0f} kHz too low would have widened the 15 W line by many MHz.")
out("   The published spectrum is 0.5 MHz wider.  Saturation can account for a few kHz, in the direction 'HU18 too low'.")
out("   This closes the curvature of fit C1 as far as saturation goes.  It rests on one spectrum and one mechanism.")

RESULT = {"pressures_mTorr": [float(v) for v in P4[:, 0]], "fig4_points": P4[:, 1].tolist(), "fig4_bars": P4[:, 2].tolist(),
          "my_intercepts": MINE[:, 0].tolist(), "my_u_intercepts": MINE[:, 1].tolist(), "u_ratio": ratio.tolist(),
          "paper_line_intercepts": [l["intercept"] for l in L3], "paper_line_slopes": slopes_paper,
          "chi2_power_fits": float(chi_tot), "dof_power_fits": dof_tot,
          "pressure_fit_paper_points": {"F": c_a, "u_F": u_a, "slope": s_a, "u_slope": us_a, "chi2": chi_a},
          "pressure_fit_my_intercepts": {"F": c_b, "u_F": u_b, "slope": s_b, "u_slope": us_b, "chi2": chi_b},
          "global": GLOBAL, "published_minus_f0_before_SOD": pub, "birge_ratio_model_C": birge,
          "light_shift_range_kHz": [float(LS.max()), float(LS.min())],
          "pressure_shift_range_kHz": [float(s_a * P4[0, 0]), float(s_a * P4[-1, 0])],
          "max_difference_from_printed": dmax,
          "width_15W_MHz": [float(abs(th_d[2])), float(u_d[2])], "width_paper_curve_MHz": float(abs(th_c[2])),
          "width_zero_power_142mTorr_MHz": w0_142, "power_broadening_MHz": [float(broad), float(u_broad)],
          "fig5_line": l5, "fig5_fit_weighted": [c5, s5], "fig5_fit_unweighted": [float(c5u), float(s5u)],
          "saturation_model": SAT}

if __name__ == "__main__":
    (HERE / "rv3_hu18_refit_output.txt").write_text("\n".join(lines) + "\n")
    (HERE / "rv3_hu18_refit.json").write_text(json.dumps(RESULT, indent=1))
