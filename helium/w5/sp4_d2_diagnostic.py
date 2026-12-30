#!/usr/bin/env python3
"""Task W5, run 48: a diagnostic, not part of any rule (NOTES 57). Why SP4's check 5 fails at its (10, 8, 1500) row.

    python helium/w5/sp4_d2_diagnostic.py > helium/w5/sp4_d2_diagnostic_output.txt   # about 3 minutes

Check D2 (pfree_trial.trial_row) replaces U'' by a random basis combination u_y on both sides, with g_y = (H - E S) y
formed in double precision from the float matrices, and asks that the assembled value equal the plain sum. This
script rebuilds D2 at (10, 8, 1500) from the committed parts twice: with g_y as the row forms it, and with g_y formed
exactly (arb, 512 bits) and then rounded to double per component (and y^T (H - E S) y, x^T S y exactly). It reads only
committed files (sp4_rows/), and writes nothing."""
import sys, json, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import flint
import sp4_shr_p as s4
import pfree_trial as pf
import pweak_trial as pk
import sh1_shr as sh
import sp1_shr_p as sp1
t0 = time.time()
om, n, ch = 10, 8, 1500
parts = [json.loads(s4.part_file(om, n, ch, k, 4).read_text()) for k in range(4)]
b, bp, *_ = s4.add_parts(parts)
st, S, H = sp1.solve_p(om)
N = len(st.basis)
y = np.random.default_rng(pf.Y_SEED).standard_normal(N)
s = float(st.s.mid()); x = np.array([float(v.mid()) for v in st.x])
Sf, Hf = pk.to_float(S), pk.to_float(H); E0 = float(st.energy.mid())
gy_d = Hf @ y - E0 * (Sf @ y)
xSy_d = float(x @ (Sf @ y))
old = flint.ctx.prec; flint.ctx.prec = 512
Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
ya = flint.arb_mat([[float(v)] for v in y])
xa = flint.arb_mat([[v] for v in st.x])
gya = Ha * ya - (Sa * ya) * st.energy
gy_a = np.array([float(gya[i, 0].mid()) for i in range(N)])
yHy_exact = float(((ya.transpose() * gya)[0, 0]).mid())
xSy_a = float(((xa.transpose() * (Sa * ya))[0, 0]).mid())
flint.ctx.prec = old
print("max |gy_d - gy_a| / max|gy_a|:", np.max(np.abs(gy_d - gy_a)) / np.max(np.abs(gy_a)), flush=True)
K, c = pf.KAPPA, sp1.QPRIME_OVER_Q
res = {}
for name, gy, yhy, xsy in (("double", gy_d, float(gy_d @ y), xSy_d), ("exact", gy_a, yHy_exact, xSy_a)):
    cols = [b, bp, b - gy, bp - K * gy]
    G, means, ortho = sh.gram(S, H, st.x, st.energy, cols)
    hr, hrp = means[0], means[1]
    t_plain = 0.5 * (G[1][0] + G[0][1])
    psi_gy = float(x @ gy) / s
    sc_y = {"qf": 0.0, "qfp": 0.0, "qg_w": 0.0, "Ufp": float(bp @ y) / s - hrp * xsy / s,
            "Uf": float(b @ y) / s - hr * xsy / s, "gQ_U": 0.0, "gP_Q": 0.0, "gP_U": yhy / s - psi_gy * (xsy / s)}
    t_y2 = 0.5 * (G[3][2] + G[2][3]) + pf.scalars_free(1, K, c, sc_y)
    scale = max(abs(K * sc_y["Uf"]), abs(sc_y["Ufp"]), abs(K * sc_y["gP_U"]))
    res[name] = (t_y2 - t_plain, scale)
    print(name, "D2 dev", t_y2 - t_plain, "scale", scale, "relative", (t_y2 - t_plain) / scale, "plain", t_plain, flush=True)
row = json.loads(s4.row_file(om, n, ch).read_text())
print("row's D2", row["checkD2_dev"], row["checkD2_scale"], row["checkD2_dev"] / row["checkD2_scale"])
print("seconds", round(time.time() - t0))
