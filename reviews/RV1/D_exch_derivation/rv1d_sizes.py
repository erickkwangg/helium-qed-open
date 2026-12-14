"""RV1 area D, check 4 (exploratory, D-004): sizes. ARITHMETIC ON PUBLISHED NUMBERS (estimates, 4-6 digits).

Sources: PYP21 = arXiv:2103.01037v2 main.tex.  E_exch formula lines 245-258; E_SE formula lines
297-320 (Z Q_3 terms at lines 301 and 317); E_VP formula (Z Q_3 term at line 390); Table 4
(lines 756, 771, 819: Q_3, Q_18, Q_52); Table 5 (lines 843-852).  1/alpha from PYP21 Table 6
caption (project value in helium/approaches/a2_piece_sizes_output.txt).  The sums of the other
first-order operators of E_exch are taken from the project's helium/approaches/
a2_piece_sizes_output.txt (rows 'exch1 ...'), not recomputed here.
"""
import mpmath as mp
mp.mp.dps = 20
alpha_inv = mp.mpf("137.035999206")
L = mp.log(alpha_inv**2 / 2)
Z = 2
states = {"2^3S": dict(Q3=mp.mpf("4.648724"), Q52=mp.mpf("8.125982"), exch=mp.mpf("-10.639"), need=mp.mpf("-3.5048")),
          "2^3P": dict(Q3=mp.mpf("4.349766"), Q52=mp.mpf("7.514290"), exch=mp.mpf("-9.950"), need=mp.mpf("-3.6503"))}
other_first_order = {"2^3S": [0.0207129, -0.0172722, -0.00602491, -0.020628, 0.00670369, 0.00879796, 0.00255041,
                              0.00262814, -0.0184664, -0.00450133, -0.01624, 0.0196812, -0.001221, 0.00686693, -0.00387141],
                     "2^3P": [0.0571461, -0.0476532, -0.00983054, -0.0336576, 0.0179167, 0.023514, -0.00248635,
                              0.00160819, -0.0286135, -0.00658604, -0.0209174, 0.0210083, -0.00356857, 0.0200697, -0.00385325]}
second_order = {"2^3S": -0.061092 + 0.000764764, "2^3P": 0.000118 - 9.78629e-5}
print("L = ln(alpha^-2/2) =", mp.nstr(L, 10))
for st, v in states.items():
    unit = Z * v["Q3"] / mp.pi                      # value of 'Z Q_3/pi'
    c_const = -mp.mpf(772) / 675 + mp.mpf(22) / 45 * mp.log(2)
    c_log = -mp.mpf(22) / 45 * L
    q52 = mp.mpf(44) / 45 * Z * v["Q52"] / mp.pi
    contact = (c_const + c_log) * unit + q52
    oth = mp.fsum(other_first_order[st])
    print("%s: Z Q3/pi = %s" % (st, mp.nstr(unit, 7)))
    print("   E_exch three-body contact term (Q3 const, Q3 log, Q52): %s + %s + %s = %s alpha^7 m"
          % (mp.nstr(c_const * unit, 6), mp.nstr(c_log * unit, 7), mp.nstr(q52, 6), mp.nstr(contact, 7)))
    print("   the 11 other first-order operators (project table): sum %s, largest single entry %s"
          % (mp.nstr(oth, 4), mp.nstr(max(abs(x) for x in other_first_order[st]), 3)))
    print("   second-order terms (project table): %s;  total %s  (PYP21 Table 5: %s)"
          % (mp.nstr(second_order[st], 4), mp.nstr(contact + oth + second_order[st], 7), mp.nstr(v["exch"], 6)))
    # split of the contact term between the two chains (momentum-space constants; log shared 80/45 : 8/45)
    print("   the anomaly needs %s alpha^7 m, i.e. a change of the coefficient of Z Q3/pi by %s"
          % (mp.nstr(v["need"], 5), mp.nstr(v["need"] / unit, 5)))
    print("   a factor 2 in the argument of the Q3 logarithm, (44/45) ln 2 * Z Q3/pi = %s alpha^7 m"
          % mp.nstr(mp.mpf(44) / 45 * mp.log(2) * unit, 5))
    # same operator in the radiative parts (not derived by X1)
    se_const = -mp.mpf(491 + 509 * Z) / 1800
    se_log = mp.mpf(1 - 11 * Z) / 15 * L
    vp = mp.mpf(1 + 13 * Z) / 105
    print("   Z Q3 terms elsewhere: E_SE constant %s, E_SE log %s, E_VP %s alpha^7 m"
          % (mp.nstr(se_const * unit, 5), mp.nstr(se_log * unit, 6), mp.nstr(vp * unit, 4)))
    print("   relative change of E_SE's log coefficient (1-11Z)/15 that equals the anomaly: %s"
          % mp.nstr(v["need"] / (se_log * unit), 3))
