"""RV1 area C: read YPP23's own Figure 1 (arXiv:2211.17062v1, figure1.eps) and compare.

The figure shows, per state, the authors' G_nlog at the all-order data points (filled
dots), their fitted value at Z = 0 with an error bar (open dot), their fit curve, and
the alpha-expansion value (diamond).  The EPS is vector graphics with integer device
coordinates, so the plotted values can be read back to about one device unit
(0.0012-0.0013 in G for the three panels).  A3 forbade R2 to read values off the figure;
the review may, as an independent check of (a) R2's reconstruction at the data points
and (b) what the authors' own extrapolation gave.

All numbers read here are ESTIMATES with a reading uncertainty of about +-1 device unit
(stated in the output).  Exploratory (D-004).

Run: python -I rv1c_figure.py /tmp/rv1-src/2211.17062v1/x/figure1.eps rv1c_reconstruct.json
"""
import json
import re
import sys
from mpmath import mp, mpf

sys.path.insert(0, ".")
import rv1c_fits as F

mp.dps = 30
f = F.f
GLYPH = {"01": "0", "02": "5", "03": "1", "04": "2", "05": "3", "06": "4", "07": ".", "08": "6", "09": "8"}


def main():
    lines = open(sys.argv[1], encoding="latin-1").read().split("\n")
    rec = json.load(open(sys.argv[2]))
    body = "\n".join(lines[1569:2628])

    # tick labels:  "x y M <hex>[...]xS"  or "x y M <hex>S"
    labels = []
    for m in re.finditer(r"(?m)^(\d+) (\d+) M <([0-9A-F]+)>(?:\[[^\]]*\]xS|S)", body):
        hx = m.group(3)
        codes = [hx[i:i + 2] for i in range(0, len(hx), 2)]
        if all(c in GLYPH for c in codes):
            labels.append((int(m.group(1)), int(m.group(2)), "".join(GLYPH[c] for c in codes)))
    # line segments "N x1 y1 M x2 y2 I K"
    segs = [tuple(int(v) for v in m.groups()) for m in re.finditer(r"N (\d+) (\d+) M (\d+) (\d+) I K", body)]
    # circles: "N a b M ... -c ... C"
    circles = []
    for m in re.finditer(r"N (\d+) (\d+) M ((?:\d+ ){6}-c (?:\d+ ){6}-c (?:\d+ ){6}-c (?:\d+ ){6}-c )C", body):
        nums = [int(v) for v in re.findall(r"\d+", m.group(0))]
        xs_, ys_ = nums[0::2], nums[1::2]
        circles.append(((min(xs_) + max(xs_)) / 2.0, (min(ys_) + max(ys_)) / 2.0, (max(xs_) - min(xs_)) / 2.0))
    # diamonds: "N a b M c d I e f I g h I C"
    diamonds = []
    for m in re.finditer(r"N (\d+) (\d+) M (\d+) (\d+) I (\d+) (\d+) I (\d+) (\d+) I C", body):
        v = [int(q) for q in m.groups()]
        diamonds.append(((v[0] + v[4]) / 2.0, (v[3] + v[7]) / 2.0))
    # polylines with >= 10 vertices
    polys = []
    for m in re.finditer(r"N (\d+ \d+) M ((?:\d+ \d+ I ){10,})K", body):
        pts = [tuple(int(q) for q in m.group(1).split())]
        v = [int(q) for q in re.findall(r"\d+", m.group(2))]
        pts += list(zip(v[0::2], v[1::2]))
        polys.append(pts)

    panels = [("2^3S_1", 723, 1743), ("2^3P_0", 1906, 2926), ("2^3P_2", 3122, 4142)]
    print("glyph map (from the Z-axis labels 0,5,10,...): %s" % GLYPH)
    for st, x0, x1 in panels:
        S = rec["states"][st]
        T = mpf(S["T"])
        print("\n" + "=" * 96)
        print("PANEL %s (frame x = %d..%d)" % (st, x0, x1))
        # x calibration: labels below the axis (y ~ 1793); tick x = label x + ~12 for one glyph; use major ticks instead
        majors = sorted(set(s[0] for s in segs if s[1] == 1751 and s[3] == 1737 and x0 - 2 <= s[0] <= x1 + 2))
        # majors are at Z = 0, 5, 10, ...
        zscale = (majors[-1] - majors[0]) / (5.0 * (len(majors) - 1))
        print("  Z axis: %d major ticks from x = %d (Z = 0) to x = %d (Z = %d): %.4f device units per unit of Z" % (
            len(majors), majors[0], majors[-1], 5 * (len(majors) - 1), zscale))
        # y calibration: major ticks (x from x0-14 to x0) matched to labels (label baseline = tick + 9)
        ymaj = sorted(s[1] for s in segs if s[0] == x0 - 14 and s[2] == x0 and s[1] == s[3])
        ylab = [(ly - 9, float(t)) for (lx, ly, t) in labels if x0 - 90 <= lx <= x0 - 60 and "." in t]
        pairs = []
        for yt in ymaj:
            near = [v for (yl, v) in ylab if abs(yl - yt) <= 2]
            if near:
                pairs.append((yt, near[0]))
        pairs.sort()
        (ya, va), (yb, vb) = pairs[0], pairs[-1]
        yscale = (ya - yb) / (va - vb)  # device units per unit of G (negative: y grows downward)
        print("  G axis: labelled ticks %s ; %.3f device units per unit of G ; one device unit = %.5f" % (
            ", ".join("%d:%.1f" % p for p in pairs), -yscale, -1 / yscale))

        def G_of(y):
            return va + (y - ya) / yscale

        def Z_of(x):
            return (x - majors[0]) / zscale

        res = 1.0 / abs(yscale)
        dots = sorted((c for c in circles if x0 + 5 < c[0] <= x1 and c[2] < 10.5), key=lambda c: c[0])
        opens = [c for c in circles if abs(c[0] - x0) < 3 and c[2] > 10.5]
        dia = [d for d in diamonds if abs(d[0] - x0) < 3]
        print("  filled dots: %d ; open dots at Z = 0: %d ; diamonds at Z = 0: %d" % (len(dots), len(opens), len(dia)))
        rows = S["rows"]
        print("  data points:  Z(read)  G(read)   my G_nlog   read - mine   (reading resolution +-%.4f)" % res)
        maxd = 0.0
        for c, r in zip(dots, rows):
            d = G_of(c[1]) - float(r["G_nlog"])
            maxd = max(maxd, abs(d))
            print("     %6.2f  %8.4f   %9.5f   %+8.4f   (table Z = %d)" % (Z_of(c[0]), G_of(c[1]), float(r["G_nlog"]), d, r["Z"]))
        print("  largest |read - mine| = %.4f = %.1f device units" % (maxd, maxd / res))
        # the authors' Z = 0 fit value and error bar
        if opens:
            oc = opens[0]
            vbar = sorted(s for s in segs if s[0] == x0 and s[2] == x0 and s[1] != s[3] and min(s[1], s[3]) > 700 and max(s[1], s[3]) < 1700
                          and abs(s[1] - s[3]) < 300 and abs(s[1] - s[3]) > 20)
            ends = sorted([s[1] for s in vbar] + [s[3] for s in vbar])
            top, bot = ends[0], ends[-1]
            g0 = G_of(oc[1])
            gbar = G_of((top + bot) / 2.0)
            half = (bot - top) / 2.0 * res
            print("  authors' fitted value at Z = 0 (open dot): centre y = %.1f -> G = %.4f ; error bar y = %d..%d -> %.4f +- %.4f" % (
                oc[1], g0, top, bot, gbar, half))
            td = G_of(dia[0][1]) if dia else None
            print("  authors' alpha-expansion value (diamond): G = %.4f ; my T = %s" % (td, f(T, 7)))
            D_auth = gbar - float(T)
            print("  ==> authors' own deviation at Z = 0:  D_auth = %.3f +- %.3f (their fit uncertainty; reading +-%.3f) ; |D|/u = %.2f" % (
                D_auth, half, res, abs(D_auth) / half))
            print("      R2 primary (A-F2): D = %s ; my F3: %s ; my F4: %s" % tuple(
                f(F.fit(*F.sel(rows, 10, 40)[1:4], F.FORMS[k])["coef"][0] - T, 4) for k in ("F2", "F3", "F4")))
        # the authors' fit curve
        pl = [p for p in polys if x0 - 2 <= p[0][0] <= x0 + 2]
        if pl:
            pts = pl[0]
            zs = [mpf(Z_of(p[0])) for p in pts]
            gs = [mpf(G_of(p[1])) for p in pts]
            print("  authors' fit curve: %d vertices from Z = %.2f to Z = %.2f ; value at Z = 0: %.4f" % (len(pts), float(zs[0]), float(zs[-1]), float(gs[0])))
            # which polynomial degree in Z reproduces the curve to the reading resolution?
            for deg in range(1, 7):
                names = ["1", "x", "x2", "x3", "x4", "x5", "x6"][:deg + 1]
                r = F.fit(zs, gs, [mpf(1)] * len(zs), names)
                resid = [sum(c * z ** k for k, c in enumerate(r["coef"])) - g for z, g in zip(zs, gs)]
                print("     polynomial of degree %d in Z through the curve vertices: max residual %.5f (= %.2f device units)" % (
                    deg, float(max(abs(q) for q in resid)), float(max(abs(q) for q in resid)) / res))
            # compare the curve with my own polynomial fits of the data (range A), evaluated at the vertices
            _, xs, ys, us, _ = F.sel(rows, 10, 40)
            for fm in ["F2", "F3", "F4", "F5"]:
                r = F.fit(xs, ys, us, F.FORMS[fm])
                dev = [sum(c * (z * F.ALPHA) ** k for k, c in enumerate(r["coef"])) - g for z, g in zip(zs, gs)]
                print("     my %s fit (range A, plan weights) minus the authors' curve: at Z = 0: %+.4f ; max over Z >= 10: %.4f" % (
                    fm, float(dev[0]), float(max(abs(d) for d, z in zip(dev, zs) if z >= 10))))
            for fm in ["F2", "F3", "F4"]:
                r = F.fit(xs, ys, [mpf(1)] * len(xs), F.FORMS[fm])
                dev = [sum(c * (z * F.ALPHA) ** k for k, c in enumerate(r["coef"])) - g for z, g in zip(zs, gs)]
                print("     my %s fit (range A, UNIT weights) minus the authors' curve: at Z = 0: %+.4f ; max over Z >= 10: %.4f" % (
                    fm, float(dev[0]), float(max(abs(d) for d, z in zip(dev, zs) if z >= 10))))
        # error bars drawn on the data points: full span per Z, compared with the plan's u_i
        eb = [s for s in segs if s[0] == s[2] and x0 + 150 < s[0] < x1 and 700 < min(s[1], s[3]) and max(s[1], s[3]) < 1700 and s[1] != s[3]]
        byx = {}
        for s in eb:
            byx.setdefault(s[0], []).extend([s[1], s[3]])
        print("  error bars drawn on the data points (half of the full span) against the per-point uncertainties used by the plan:")
        print("      Z    authors' bar   plan u_i (linear sum)   quadrature   bar / linear")
        for (xx, ys_), r in zip(sorted(byx.items()), rows):
            half = (max(ys_) - min(ys_)) / 2.0 * res
            ul = float(mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]))
            uq = float((mpf(r["u_se"]) ** 2 + mpf(r["u_vp"]) ** 2 + mpf(r["u_2ph"]) ** 2) ** 0.5)
            print("     %2d    %.4f         %.4f                  %.4f       %.2f" % (r["Z"], half, ul, uq, half / ul))
        # fits of the points as read from the figure (plan weights): how much do the small differences at Z = 10, 12 matter?
        _, xs, ys, us, _ = F.sel(rows, 10, 40)
        yfig = [mpf(G_of(c[1])) for c in dots]
        print("  fits of the points as READ FROM THE FIGURE (plan weights); reading noise = sum|c_i| x half a device unit")
        for fm in ["F2", "F3", "F4"]:
            r = F.fit(xs, yfig, us, F.FORMS[fm])
            r0 = F.fit(xs, ys, us, F.FORMS[fm])
            noise = sum(abs(c) for c in r["c"][0]) * res / 2
            print("     %s: D(figure points) = %s (reading noise +-%s) ; D(printed tables) = %s ; authors' curve at Z = 0 gives %s ; their open dot %s" % (
                fm, f(r["coef"][0] - T, 4), f(noise, 2), f(r0["coef"][0] - T, 4), f(mpf(G_of(pl[0][0][1])) - T, 4) if pl else "-",
                f(mpf(gbar) - T, 4) if opens else "-"))


if __name__ == "__main__":
    main()
