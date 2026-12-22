#!/usr/bin/env python3
"""W3 step 4: RULE E3P for E_L3 of helium 2^3P, from rows of el3_p_pl3.py. Run 23 (2026-12-22).
Every number is an **estimate**. This file is pushed before the rows named "new" below exist and before any
E0(K), any fit of a row or any estimate of E_L3 of 2^3P has been formed.

    python helium/w3/el3_p_rule.py --smoke                      # rows of the smaller states as V and W; prints NO number
    python helium/w3/el3_p_rule.py --out helium/w3/el3_23P.json # the rule, once, when the new rows exist

WHAT I HAD SEEN WHEN THIS RULE WAS WRITTEN (rule R0 of NOTES.md)
- Published numbers: THE LEAD IS NOT BLIND. Run 7 saw the published E_L3 of 2^3P, run 8 all of the 2^3P column of
  YPP18's Table 1, and the task's notes, which every run reads, print it: -1045.271(8). It was before me in this
  run (23) as a line of those notes. That is why every choice is fixed here: the form, the grids, the rows, the
  terms of u, the laws of the one-sided terms, the limits.
- Our own rows of 2^3P: every stored row of el3_p_pl3_rows/ and every chain of el3_p_chain_rows/ (runs 17 to 23),
  their checks and sum rules, and DIFFERENCES between two rows only: the change of a family's part of kPt, of
  the low integral and of a fitted limit (the fit of the difference of two rows' low integrals, for the forms and
  grids used below). Pointwise: kPt minus our large-k form minus the scaled He+ remainder, on whole rows at the
  states Omega = 6, 10, 12 (runs 18 to 22; the quantity of guard G6 below, without the factor k). No E0(K), no fit
  of a single row and no estimate of E_L3 of 2^3P was formed in runs 16 to 22 or in this run before the push.
- So I know every term of u that is made of seen rows and chains, and say so (`SEEN_TERMS` below holds the
  numbers as I read them before the push; the rule computes them again from the files): the directions (b)
  whose rows were stored at the push (el3_p_explore_run23.txt; 31 of the 32) sum to 0.0454, the tails (d) to
  0.0137, the caps (d') to 0.0007, the even families' spreads (e) to 0.0037, the quadrature (c) to 2e-8. The
  state's step Omega 10 -> 12 was -0.0054 on run 18's smaller families (not on the value's), so term (a) will be
  near 0.011. Not known: the value; the forms' spread (f); the residuals; the fitted p and m of any row; check
  C5 on any 2^3P row; the step of the one direction whose row is new (3F^o's half steps).
- Three rows of this run that the rule does NOT use, all of them tries at the ladder with half steps (21 rungs)
  for 3S^e, all read before the push:
    the selected family (1119 functions) broke down in double precision: check 2 1.8e10 (2.8e-10 for the same
      family with a third spectator exponent), noise check 7 2e15. Not stored.
    the family with every function to 2 on the rungs (447 functions) half broke down: check 2 4.0e-6 (my limit
      is 1e-7), noise 0.016 in a fitted limit, which moved by -0.011: noise. Not stored.
    the smallest family, every function to 1 on the rungs (S6_Se_r1_half, 195 functions, stored), passes its
      checks, and its fitted limit moves by +0.067. But that family is no model of the value's: its fitted limit
      lies 24.4 from the value's family's (the family with every function to 2 lies 0.34 from it), and it holds
      81 per cent of the closure of the two source vectors (the value's family 99.98). The step is 0.3 per cent
      of what that family lacks. I do NOT count it. A reader who thinks it belongs in u adds 0.134.
  In place of half steps the rule measures for 3S^e the two things that double precision holds (see (b)). I
  named both before I read them: three rungs for two on the family with every function to 2 moved its fitted
  limit by -0.0051 (the forms disagree: -0.002 to -0.033; that family lies 0.34 from the value's, so this too
  partly shows what the family lacks; it is counted, and is the largest term of (b)); the selected family on a
  ladder moved by half a step, by -0.00002.
- el3_p_estimator_test.py (this run, before the push), which uses no helium number.
- This file's own code before the push: tests/test_w3_el3_p_rule.py, on made-up rows (a known limit is returned,
  every term of u is recomputed by hand, every guard fires) and on a pair of 2^3S rows (the estimator, the forms,
  the test of the constants and check C5 are those of rules E3a and E3b). The option --smoke (seen rows in place
  of V and W; it prints only that the code ran) was NOT run before the push: it forms E0(K) of a 2^3P row in
  memory, and the tests above cover the same code.
- What I expect: u between 0.08 and 0.11, with the directions (about 0.05), the tail of 3F^o's second pair
  (0.0126) and the state (0.011) as its largest terms. That is E_L3's share of the first target
  (u(E_L) <= 0.35), not of the second (0.035).

THE ESTIMATOR (rule E3b's, with the principal value; the reading functions of el3_p_pl3.py)
    E0(K) = (2/3 pi) [PV int_0^K kPt dk - (A_3 K + 2 B_3 sqrt K + (C_3/2) ln^2 K + D_3 ln K) + rho T_H(K)],
            kPt(k) = k sum_n W_n/(omega_n + k) over the pseudostates of the six families (el3_p_pl3.weights; the
            pseudostate that is the reference state itself is kept: guard G4 bounds its term);
            the principal value in closed form (el3_p_pl3.low_integral; one negative omega, 2^3S);
            rho = B_3(2^3P)/B_3(He+ 1s), T_H: the exact He+(1s) tail (el3_tail.t_hydrogen);
    form LW:  E0(K) = E - p x - x^2 (q + s ln K) + m K/1000,      x = K^-1/2, least squares, equal weights;
    est(row) = E of form LW on the grid G9: K = 150, 200, 300, 500, 700, 1000, 1500, 2000, 3000.
Constants: A_3 of rule A3P (run 13), B_3, C_3, D_3 of rule D3 (run 5), read by el3_p_pl3.constants.
Why the linear term: a basis that lacks weight far below K, or a state whose own A_3 is not the true one, shifts
kPt by a constant and E0(K) by a term linear in K (NOTES.md 15b, 26h, 27). With the term m K any constant in kPt
drops out of est, so A_3 does not enter the value. FORMS WITHOUT THE LINEAR TERM ARE NOT USED, not even in the
spread: every step of runs 17 to 22 moved them ten to a hundred times more than the forms with it.

ROWS (el3_p_pl3.py build; order 8; the ladder 5, 10, ..., 5120; bulk sets at Omega = 3; check 3 at 512 bits)
  The six families of the value (NOTES.md 26, 30i), the same in V, W and at the state Omega = 6:
    Po  --rung-spec Po any:any:1 q1k:3/5:4:1:1  --bulk-spec Po 5/2 5/2 1k:any:16:3:any:3      660 functions
    Do  --rung-spec Do any:any:1 n1k:3/5:2:1:1  --bulk-spec Do 5/2 5/2 any:any:16:3:any:3     484
    Fo  --rung-spec Fo any:any:1 112k:3/5:4:1:1 --bulk-spec Fo 5/2 5/2 any:any:18:2:any:2     874
    Se  --rung-spec Se any:any:2 dk:3/5:5:3:2                                                 599
    Pe  --rung-spec Pe any:any:1 Ak:3/5:4:1:1                                                 253
    De  --rung-spec De any:any:1 12k:3/5:4:1:1                                                483
  new, not started before this file is pushed (three partial rows with the state at Omega = 12, 910 functions):
    S12_Fo_dp35_T4_b55_18a2b2      --omega-s 12 --families Fo        with the options of Fo above
    S12_PoDo_dp35_T4_b55_16a3b3    --omega-s 12 --families Po Do     with the options of Po and Do above
    S12_SePeDe_pp35_T5             --omega-s 12 --families Se Pe De  with the options of Se, Pe, De above
    V = the whole row put together from these three (el3_p_pl3.merge): the value's row.
  seen (the state at Omega = 10, 572 functions; runs 18, 22 and 23):
    W = S10_Fo_dp35_T4_b55_18a2b2 + S10_PoDo_dp35_T4_b55_16a3b3 + S10_Se_pp35_T5 + (Pe, De of S10_SePeDe_pp35_T4):
        the same six families. (S10_Se_pp35_T5 was finished a few minutes before the push: its checks are read,
        nothing else of it.)
  The state at Omega = 6 (partial rows of runs 17 to 23): the rows of `DIRECTIONS` and `ORDER` below. Seen: all
    but the one of `NEW_DIRECTION_ROWS`, S6_Fo_dp35_T4_half (--omega-s 6 --families Fo --rung-spec Fo any:any:1
    112k:3/5:4:1:1 on the 21 rungs 5, 15/2, 10, 15, ..., 5120). That row was being computed when this file was
    pushed: started before the push, not finished and not read.
  seen: the chains of `TAILS`, `CAPS`, `EVEN` below (el3_p_chain_rows/; the state at Omega = 6).

VALUE: est(V). Nothing is added for the functions that V lacks: the one-sided terms of (d) say how far est(V) is
expected to lie from the limit and on which side, and they are part of u in full.

u, added linearly (PREREGISTRATION.md section 2, rule R1 of NOTES.md):
  (a) the state: 2 |est(V) - est(W)|, the last step of the standard sequence Omega = 10 -> 12.
  (b) the families, one step in each direction, each 2 |est(step) - est(from)| for one family between two partial
      rows at the state Omega = 6 (the fit of the difference of the two rows' low integrals; `DIRECTIONS`):
      for each of the six families
        the ladder with half steps (21 rungs); for Se, where 21 rungs break down (above), two rows in their
        place: a ladder with three rungs for every two (16 rungs: 5, 8, 25/2, 20, ..., 5120) on the family with
        every function to 2 on the rungs, and the selected family on a ladder moved by half a step (12 rungs,
        3.75 to 7680);
        a third spectator exponent, 1, on the rungs;
        the bulk sets one step up (3 -> 4 on top of the value's family for the odd ones; 3 -> 5, 3 -> 5, 3 -> 4
        for Se, Pe, De);
        the rungs against a fuller or another set (Po: the plain functions to a + b + c <= 2; Do: the selected
        channel to total power 4; Fo, De: every function to 2 in place of the selection; Se: every function to
        3 in place of the selection, and every function to 3 with the selection (its union); Pe: every function
        to 2 with the selection (its union));
        the ladder's top 5120 -> 20480 (run 17's rows, on the families with a + b + c <= 1 on the rungs; Se on
        its family with 2).
      A NEW row that fails: if a row of `NEW_DIRECTION_ROWS` fails guard G1 or G3, that is a failed measurement
      of its direction, not a failure of the value's rows. The direction's term is then twice the largest
      measured term of (b) (four times the largest absolute step), and the output names it. Fixed here because
      rows of one direction broke down in this run. Rows seen at the push and every part of V and W get no
      such allowance.
  (c) quadrature order 8 -> 10: |est step| of the two families measured, Do and Fo (`ORDER`).
  (d) the powers of r12 on the state's second exponent pair, (5/2, 5/2), beyond the last one read. ONE-SIDED
      (every cut adds weight of one sign: est rises), counted in full. For each chain of `TAILS` (cuts by total
      power that the guard reads; steps s_i of the fitted limit, LW on G9), with the last four steps read:
        G4 = s_last r/(1 - r), r = (s_last/s_first)^(1/3)           (steps that keep their mean ratio)
        P4 = the sum beyond the last power of steps that fall like a power of the total power, fitted to the
             first and the last of the four (el3_p_explore_run20.tails); used only if it is finite
        G6 = the same as G4 from the last six steps
      tail(chain) = the largest of G4, P4 (if finite), G6 and 2 s_last. The family's term is the largest tail
      over its chains: Fo: both chains of S6_Fo_b55_T24a2b2_guard_sum8 (caps of 2, read to 18: the value's
      functions; caps of 1, read to 19); Do and Po: the chain with caps of 3 (the value's functions).
  (d') what the caps on the electrons' powers leave out, each 2 |difference of two cuts| (`CAPS`): Fo: every
      function of the pair to total power 10 against caps of 2; Do: every function to 8 against caps of 3;
      Po: caps of 4 against caps of 3 at 16.
  (e) the even families' dependence on the functions of the second pair (nothing is added there; their cuts move
      a fitted limit either way, NOTES.md 30c). TWO-SIDED. For each of Se, Pe, De: over the cuts from total power
      10 on of the three chains by total power (caps of 4, 3, 2), the larger of the spread of the fitted change
      and of its largest absolute value (`EVEN`).
  (f) forms and grids: the spread (largest minus smallest) for V of five estimates, all with the linear term:
        LW on G9 (the value), QW on G9, LW on M (200 ... 2000), LW on hi (300 ... 3000), LW on K = 300 ... 5000.
  (g) constants: sum over A_3, B_3, C_3, D_3 of |est(V) with the constant moved by its u - est(V)| (rho moves
      with B_3).
  (h) E_L3(He+ 1s): rho times its u (rule H).
  (n) the noise of the source vectors: the sum over the six families of V of check 7's `fitted_LW_G9` (a model
      of the rounding of the sums on nearly dependent functions, NOTES.md 29; taken linearly).
  (t) the estimator on the exactly known case (el3_p_estimator_test.json, made before this push; a 1s ion of
      charge near 2 with He+ as its tail model; no weight is missing there, so it measures what the extra
      parameter costs). The error of LW on G9 there is proportional to the fitted p. The term is
        kappa max(|p of V's fit|, 10),      kappa = the largest |error/p| over the stored cases,
      so it is at least the error at |p| = 10 and grows with the row's own p (run 15's lesson, NOTES.md 23e).
A row or chain that does not exist when the rule is applied makes the rule give NO value.

GUARDS (any failure: no value)
  G1  every row used: |norm - 1| <= 1e-9 (seen: 7.1e-12 or better), |<L^2> - 2| <= 1e-12 (3.6e-15), the split of
      the symmetric source <= 1e-12 (4.2e-16); check 1 <= 1e-9 (3.5e-11; 7.8e-11 on run 18's even families at
      the state Omega = 12) and check 2 <= 1e-7 (9.6e-10) for the even families; check 3 <= 1e-7 on every family
      of the row (seen: 5.2e-8 or better; 2.4e-8 on W).
  G2  the three new rows: check 7 exists for every family, and its sum over the six families (the term (n)) is
      at most 1e-4 (seen at the states Omega = 6 and 10: 1.3e-5, nearly all of it 3F^o's).
  G3  every row used: exactly one negative omega in the 3S^e family, within 1e-6 of -0.042065 (the 2^3S state
      below 2^3P; seen: -0.0420645 to -0.0420652); none in Do, Fo, Pe, De; in Po none, or the one pseudostate
      that is the reference state itself with |omega| <= 1e-6 (run 19: a family that describes the state better
      than the state's own basis puts it a few 1e-9 below).
  G4  V and W: the reference state inside 3P^o has overlap >= 0.999999 (seen: 0.99999998), |omega| <= 1e-6
      (3.9e-8) and (2/3 pi) |W_ref| 3000 <= 1e-6 (7e-12): its term in E0(3000).
  G5  row V: the largest residual of form LW on G9 is below 1e-3 (rule E3b's limit; its size is not seen on any
      2^3P row).
  G6  row V, a test of the constants against the response itself that is not a fit (rule E2P's G5): at
      k = 300, 1000, 3000,   Delta(k) = k [kPt - (A_3 + B_3/sqrt k + C_3 ln k/k + D_3/k) - rho w_H(k)]
      (w_H: the same remainder of the exact He+ response) must satisfy |Delta| <= 1. Seen on W, the whole row
      at the state Omega = 10 with the value's six families (this run): 0.008, 0.036, 0.13; C_3 ln k + D_3 is
      -2376 at k = 1000, so this tests that sum to 0.04 per cent, and A_3 to 3e-4 at k = 3000.
  G7  V's three rows and W's four are the bases this rule names (the state's Omega and size, the options, the
      numbers of functions, the order, the ladder).
  Reported, NOT a guard: check C5 as rules E2a and E3b made it (a joint free fit of A, B, C, D to kPt minus the
      scaled He+ response on 24 points in [100, 2000]). I have not seen this fit on any 2^3P row and will not
      guess a limit for it: guessed limits cost rules E3a and S2 their values.

WHAT THIS RULE'S u DOES NOT COVER (known gaps)
  - a state of another kind (a third exponent pair): for E_L2 it gave a smaller step than the standard sequence
    (0.0100 against 0.0232, rule E2P); here only the standard sequence is measured;
  - more than one step in each direction, and cross effects of two directions; every direction is measured with
    the state at Omega = 6, most of them on run 18's selected family without the second pair's functions;
  - the tails of (d) are guesses from the last steps read, under two laws; a slower law would give more. The
    d-wave vector q1 on 3P^o's second pair, and functions on the first bulk pair beyond those of the direction
    "bulk sets one step up";
  - the quadrature order for Po, Se, Pe, De (measured for Do and Fo only); the ladder's top on the selected
    families (measured on run 17's families); a ladder twice as dense for 3S^e (21 rungs break down in double
    precision; a ladder one and a half times as dense is measured without the selected functions, and the
    selected family on a ladder moved by half a step);
  - the even families' scatter (e) for other selections than the three read, and at a larger state;
  - if the remainder of 2^3P has terms that the forms lack, the spread (f) does not show them; the exactly known
    case of (t) is a 1s state, not a 2p one;
  - D_3 is YPP18's formula with our operator values (rule D3, run 5): if the formula were incomplete for a P
    state at the level G6 and C5 cannot see, our value and the published one would share the error;
  - the double-precision diagonalization beyond check 3; check 7 is a model, good to a factor of about 3;
  - the no-repulsion test of NOTES.md section 5 (item 5): this value has NOT passed it.

THEN, and only after el3_23P.json with the value is pushed: a script compares it with YPP18 Table 1 and PYP21
Table 1 under the section 2 rule. E_L3 of 2^3P is an intermediate row of the preregistered E_L, not the
confirmatory total.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el2_p_pl2  # noqa: E402   (fit: the forms L, Q, LW, QW)
import el3_p_pl3 as drv  # noqa: E402
import el3_tail  # noqa: E402

ROWS = HERE / "el3_p_pl3_rows"
CHAINS = HERE / "el3_p_chain_rows"
GRIDS = dict(drv.GRIDS, wide=[300, 500, 700, 1000, 1500, 2000, 3000, 5000])
VARIANTS = (("LW", "G9"), ("QW", "G9"), ("LW", "M"), ("LW", "hi"), ("LW", "wide"))
FAMILIES = drv.ODD + drv.EVEN

# The six families of the value: the options of el3_p_pl3.py build and the numbers of functions.
RUNG_SPEC = {"Po": ["any:any:1", "q1k:3/5:4:1:1"], "Do": ["any:any:1", "n1k:3/5:2:1:1"], "Fo": ["any:any:1", "112k:3/5:4:1:1"],
             "Se": ["any:any:2", "dk:3/5:5:3:2"], "Pe": ["any:any:1", "Ak:3/5:4:1:1"], "De": ["any:any:1", "12k:3/5:4:1:1"]}
BULK_SPEC = {"Po": [["5/2", "5/2", "1k:any:16:3:any:3"]], "Do": [["5/2", "5/2", "any:any:16:3:any:3"]],
             "Fo": [["5/2", "5/2", "any:any:18:2:any:2"]]}
SIZES = {"Po": 660, "Do": 484, "Fo": 874, "Se": 599, "Pe": 253, "De": 483}
LADDER = ["5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120"]
STATE_N = {6: 168, 10: 572, 12: 910}

# A whole row is put together from partial rows: (file, the families taken from it).
V_PARTS = (("S12_SePeDe_pp35_T5", ("Se", "Pe", "De")), ("S12_PoDo_dp35_T4_b55_16a3b3", ("Po", "Do")),
           ("S12_Fo_dp35_T4_b55_18a2b2", ("Fo",)))
W_PARTS = (("S10_SePeDe_pp35_T4", ("Pe", "De")), ("S10_Se_pp35_T5", ("Se",)), ("S10_PoDo_dp35_T4_b55_16a3b3", ("Po", "Do")),
           ("S10_Fo_dp35_T4_b55_18a2b2", ("Fo",)))
# Rows that did not exist when this file was pushed. NEW_DIRECTION_ROWS: rows of `DIRECTIONS` that were still
# being computed; see "A NEW row that fails" under (b) in the docstring.
NEW_DIRECTION_ROWS = ("S6_Fo_dp35_T4_half",)
NEW = tuple(name for name, _ in V_PARTS) + NEW_DIRECTION_ROWS
# --smoke: SEEN rows in place of V and W (a diagnostic of the code; prints no number; not the rule)
SMOKE_V = W_PARTS
SMOKE_W = (("S6_Se_pp35_T5", ("Se",)), ("S6_Pe_pp35_T4", ("Pe",)), ("S6_De_pp35_T4", ("De",)),
           ("S6_Po_dp35_T4_b55_16a3b3", ("Po",)), ("S6_Do_dp35_T2_b55_16a3b3", ("Do",)), ("S6_Fo_dp35_T4_b55_18a2b2", ("Fo",)))

# (b): (label, family, row, base); each term is 2 |fitted step of that family between the two rows|.
DIRECTIONS = (
    ("Po: half steps of the ladder", "Po", "S6_Po_dp35_T4_half", "S6_Po_dp35_T4"),
    ("Po: a third spectator exponent", "Po", "S6_Po_dp35_T4_sp1", "S6_Po_dp35_T4"),
    ("Po: bulk sets 3 -> 4 on the value's family", "Po", "S6_Po_bulk4_dp35_T4_b55_16a3b3", "S6_Po_dp35_T4_b55_16a3b3"),
    ("Po: the plain functions to 2 on the rungs", "Po", "S6_Po_dp35_T4_plain2", "S6_Po_dp35_T4"),
    ("Po: the ladder's top to 20480", "Po", "S6_O3_top20480", "S6_O3"),
    ("Do: half steps of the ladder", "Do", "S6_Do_dp35_T2_half", "S6_Do_dp35_T2"),
    ("Do: a third spectator exponent", "Do", "S6_Do_dp35_T2_sp1", "S6_Do_dp35_T2"),
    ("Do: bulk sets 3 -> 4 on the value's family", "Do", "S6_Do_bulk4_dp35_T2_b55_16a3b3", "S6_Do_dp35_T2_b55_16a3b3"),
    ("Do: the selected channel on the rungs to total power 4", "Do", "S6_Do_dp35_T4", "S6_Do_dp35_T2"),
    ("Do: the ladder's top to 20480", "Do", "S6_O3_top20480", "S6_O3"),
    ("Fo: half steps of the ladder", "Fo", "S6_Fo_dp35_T4_half", "S6_Fo_dp35_T4"),
    ("Fo: a third spectator exponent", "Fo", "S6_Fo_dp35_T4_sp1", "S6_Fo_dp35_T4"),
    ("Fo: bulk sets 3 -> 4 on the value's family", "Fo", "S6_Fo_bulk4_dp35_T4_b55_18a2b2", "S6_Fo_dp35_T4_b55_18a2b2"),
    ("Fo: every function to 2 on the rungs in place of the selection", "Fo", "S6_Fo_r2", "S6_Fo_dp35_T4"),
    ("Fo: the ladder's top to 20480", "Fo", "S6_O3_top20480", "S6_O3"),
    ("Se: in place of half steps, three rungs for two (16 rungs) on the family with every function to 2", "Se",
     "S6_Se_r2_dense", "S6_O3_oddbulk4_SePe_r2"),
    ("Se: in place of half steps, the selected family's ladder moved by half a step (3.75 to 7680)", "Se",
     "S6_Se_pp35_T5_shift", "S6_Se_pp35_T5"),
    ("Se: a third spectator exponent", "Se", "S6_Se_pp35_T5_sp1", "S6_Se_pp35_T5"),
    ("Se: bulk sets 3 -> 5", "Se", "S6_Se_bulk5_pp35_T5", "S6_Se_pp35_T5"),
    ("Se: every function to 3 on the rungs in place of the selection", "Se", "S6_Se_r3", "S6_Se_pp35_T5"),
    ("Se: every function to 3 on the rungs with the selection", "Se", "S6_Se_r3_pp35_T5", "S6_Se_pp35_T5"),
    ("Se: the ladder's top to 20480", "Se", "S6_Se_r2_top20480", "S6_O3_oddbulk4_SePe_r2"),
    ("Pe: half steps of the ladder", "Pe", "S6_Pe_pp35_T4_half", "S6_Pe_pp35_T4"),
    ("Pe: a third spectator exponent", "Pe", "S6_Pe_pp35_T4_sp1", "S6_Pe_pp35_T4"),
    ("Pe: bulk sets 3 -> 5", "Pe", "S6_Pe_bulk5_pp35_T4", "S6_Pe_pp35_T4"),
    ("Pe: every function to 2 on the rungs with the selection", "Pe", "S6_Pe_r2_pp35_T4", "S6_Pe_pp35_T4"),
    ("Pe: the ladder's top to 20480", "Pe", "S6_O3_top20480", "S6_O3"),
    ("De: half steps of the ladder", "De", "S6_De_pp35_T4_half", "S6_De_pp35_T4"),
    ("De: a third spectator exponent", "De", "S6_De_pp35_T4_sp1", "S6_De_pp35_T4"),
    ("De: bulk sets 3 -> 4", "De", "S6_De_bulk4_pp35_T4", "S6_De_pp35_T4"),
    ("De: every function to 2 on the rungs in place of the selection", "De", "S6_De_r2", "S6_De_pp35_T4"),
    ("De: the ladder's top to 20480", "De", "S6_O3_top20480", "S6_O3"),
)
# (c): (label, family, row, base); each term is |fitted step| (not doubled: a change of the rule, not a step of a basis)
ORDER = (("Do: quadrature order 10", "Do", "S6_Do_dp35_T2_o10", "S6_Do_dp35_T2"),
         ("Fo: quadrature order 10", "Fo", "S6_Fo_dp35_T4_o10", "S6_Fo_dp35_T4"))
# (d): family -> the chains (file, chain) whose tails are read
TAILS = {"Fo": (("S6_Fo_b55_T24a2b2_guard_sum8", "t"), ("S6_Fo_b55_T24a2b2_guard_sum8", "t:a<=1,b<=1")),
         "Do": (("S6_Do_b55_T16a4b4_guard", "t:a<=3,b<=3"),),
         "Po": (("S6_Po_b55_T16a4b4_guard", "t:a<=3,b<=3"),)}
# (d'): family -> ((file, chain, total power), (file, chain, total power)): twice the difference of the two cuts
CAPS = {"Fo": (("S6_Fo_b55_T10", "t", 10), ("S6_Fo_b55_T24a2b2_guard_sum8", "t", 10)),
        "Do": (("S6_Do_b55_T8", "t", 8), ("S6_Do_b55_T16a4b4_guard", "t:a<=3,b<=3", 8)),
        "Po": (("S6_Po_b55_T16a4b4_guard", "t", 16), ("S6_Po_b55_T16a4b4_guard", "t:a<=3,b<=3", 16))}
# (e): family -> (file, the chains by total power, the first total power compared)
EVEN = {fam: (f"S6_{fam}_b55_T16a4b4_guard", ("t", "t:a<=3,b<=3", "t:a<=2,b<=2"), 10) for fam in drv.EVEN}

LIMITS = {"norm": 1e-9, "L2": 1e-12, "split": 1e-12, "check1": 1e-9, "check2": 1e-7, "check3": 1e-7, "noise": 1e-4,
          "omega_2S": -0.042065, "omega_2S_window": 1e-6, "reference_omega": 1e-6, "reference_overlap": 0.999999,
          "reference_term": 1e-6, "residual": 1e-3, "delta": 1.0}
DELTA_KS = (300.0, 1000.0, 3000.0)
P_FLOOR = 10.0
# What I had read from the seen rows and chains before the push (alpha^7 m; the rule computes them again).
SEEN_TERMS = {"(b) the directions stored at the push": 0.0454,
              "(d) Fo": 0.0126, "(d) Do": 0.00038, "(d) Po": 0.00070, "(d') Fo": 0.00057, "(d') Do": 0.000075,
              "(d') Po": 0.000012, "(e) Se": 0.00049, "(e) Pe": 0.00130, "(e) De": 0.00189}


# ------------------------------------------------------------------------------------------------
# Rows
# ------------------------------------------------------------------------------------------------
def load_rows(folder=ROWS):
    return {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(folder).glob("*.json"))}


def assemble(rows, parts):
    """A whole row from partial rows: every family from the one part that names it (el3_p_pl3.merge)."""
    named = [fam for _, fams in parts for fam in fams]
    if sorted(named) != sorted(FAMILIES):
        raise ValueError(f"the parts must name each of the six families once, not {named}")
    name0, fams0 = parts[0]
    row = {k: v for k, v in rows[name0].items() if k != "families"}
    row["families"] = {fam: rows[name0]["families"][fam] for fam in fams0}
    for name, fams in parts[1:]:
        row = drv.merge(row, rows[name], list(fams))
    return row


def part_shape(row, fam):
    """What guard G7 compares for one family of a row."""
    return {"omega": row["omega"], "omega_family": row.get("omega_family") or {}, "rungs": row["rungs"],
            "rung_spec": (row.get("rung_spec") or {}).get(fam), "bulk_spec": (row.get("bulk_spec") or {}).get(fam),
            "spectators": list(row["spectators"]), "order": row["order"], "plain_rule": row["plain_rule"],
            "N": row["families"][fam]["N"]}


def expected_shape(fam):
    return {"omega": 3, "omega_family": {}, "rungs": LADDER, "rung_spec": RUNG_SPEC[fam], "bulk_spec": BULK_SPEC.get(fam),
            "spectators": list(drv.SPECTATORS), "order": 8, "plain_rule": False, "N": SIZES[fam]}


# ------------------------------------------------------------------------------------------------
# The estimator
# ------------------------------------------------------------------------------------------------
def bracket(c, K):
    return c["A3"] * K + 2 * c["B3"] * math.sqrt(K) + c["C3"] / 2 * math.log(K) ** 2 + c["D3"] * math.log(K)


def e0(row, K, c, tail=None):
    """E0(K) of the docstring for a whole row. tail: T_H(K) if the caller has it (the tests pass their own)."""
    t = el3_tail.t_hydrogen(float(K)) if tail is None else tail
    return drv.PREF * (drv.low_integral(row, K) - bracket(c, K) + el3_tail.rho(c["B3"]) * t)


def fit_row(row, c, form="LW", grid="G9"):
    """(E, coefficients, residuals) of the fit of the row's E0(K) on a grid."""
    Ks = GRIDS[grid]
    return el2_p_pl2.fit(Ks, [e0(row, K, c) for K in Ks], form)


def est(row, c, form="LW", grid="G9"):
    return fit_row(row, c, form, grid)[0]


def moved(c, name, du):
    out = dict(c)
    out[name] = c[name] + du
    return out


def variants(row, c):
    return {f"{form} on {grid}": est(row, c, form, grid) for form, grid in VARIANTS}


def delta(row, c, ks=DELTA_KS):
    """Guard G6: k [kPt - large-k form - rho w_H] at each k (pointwise; not a fit)."""
    rho = el3_tail.rho(c["B3"])
    return [float(k * (drv.remainder(row, [k], c)[0] - rho * el3_tail.w_hydrogen(float(k)))) for k in ks]


def c5(row, c, drop_last=False):
    """Check C5 (reported): a joint free fit of A, B, C, D to kPt - rho kPt_H on 24 geometric points in
    [100, 2000] with the tail terms k^-3/2, ln k/k^2, k^-2 (rule E3a's fit); returns fit - exact."""
    ks = np.geomspace(100, 2000, 24)
    rho = el3_tail.rho(c["B3"])
    h = el3_tail.hydrogen_constants()
    d = drv.kpt(row, ks) - rho * np.array([el3_tail._kpt_h(float(k)) for k in ks])
    exact = [c["A3"] - rho * h["A"], 0.0, 0.0, c["D3"] - rho * h["D"]]
    cols = [np.ones_like(ks), ks**-0.5, np.log(ks) / ks, 1 / ks, ks**-1.5, np.log(ks) / ks**2, ks**-2.0]
    if drop_last:
        cols = cols[:-1]
    M = np.stack(cols, axis=1)
    scale = np.max(np.abs(M), axis=0)
    coef, *_ = np.linalg.lstsq(M / scale, d, rcond=None)
    coef = coef / scale
    return {"ABCD"[i]: float(coef[i] - exact[i]) for i in range(4)}


# ------------------------------------------------------------------------------------------------
# The terms made of chains
# ------------------------------------------------------------------------------------------------
def load_chain(name, text, folder=CHAINS):
    d = json.loads((pathlib.Path(folder) / f"{name}.json").read_text())
    return next(c for c in d["chains"] if c["chain"] == text)


def read_cuts(chain):
    """The cuts that the guard reads (a chain without the guard has no mark: every cut counts as read)."""
    out = []
    for cut in chain["cuts"]:
        if not cut.get("read", True):
            break
        out.append(cut)
    return out


def tail(values, fitted):
    """Term (d) for one chain: the cuts' total powers and fitted changes (LW on G9), read cuts only."""
    import el3_p_explore_run20 as r20
    steps = [b - a for a, b in zip([0.0] + list(fitted), fitted)]
    if len(steps) < 6 or not all(s > 0 for s in steps[-6:]):
        raise ValueError("a tail needs six last steps of one (positive) sign")
    t = r20.tails(steps, list(values))
    r6 = (steps[-1] / steps[-6]) ** (1 / 5)
    out = {"read_to": values[-1], "last_step": steps[-1], "G4": t["geometric"], "ratio4": t["ratio"],
           "P4": t["power_law"] if math.isfinite(t["power_law"]) else None, "exponent4": t["exponent"],
           "G6": steps[-1] * r6 / (1 - r6), "ratio6": r6}
    out["tail"] = max(v for v in (out["G4"], out["P4"], out["G6"], 2 * steps[-1]) if v is not None)
    return out


def chain_tail(name, text, folder=CHAINS):
    cuts = read_cuts(load_chain(name, text, folder))
    return tail([x["value"] for x in cuts], [x["fitted_LW_G9"] for x in cuts])


def cut_at(name, text, power, folder=CHAINS):
    cuts = [x for x in read_cuts(load_chain(name, text, folder)) if x["value"] == power]
    if len(cuts) != 1:
        raise ValueError(f"{name} {text}: no read cut at {power}")
    return cuts[0]["fitted_LW_G9"]


def even_scatter(name, texts, first, folder=CHAINS):
    """Term (e) for one even family: over the cuts from total power `first` on of the chains `texts` (read or
    not: the noise of these chains is 3e-6 at most, NOTES.md 30d), the spread of the fitted change and its
    largest absolute value; the term is the larger."""
    late = [x["fitted_LW_G9"] for text in texts for x in load_chain(name, text, folder)["cuts"] if x["value"] >= first]
    spread, largest = max(late) - min(late), max(abs(v) for v in late)
    return {"spread": spread, "largest": largest, "term": max(spread, largest), "cuts": len(late)}


# ------------------------------------------------------------------------------------------------
# Guards
# ------------------------------------------------------------------------------------------------
def row_guards(row):
    """Guards G1 and G3 on one stored row (whole or partial): the list of what fails."""
    bad = []
    ch = drv.checks(row)
    if not (ch["norm"] <= LIMITS["norm"] and ch["L2"] <= LIMITS["L2"] and ch["split"] <= LIMITS["split"]):
        bad.append("G1 norm, <L^2> or split")
    if ch["check1"] is not None and not (ch["check1"] <= LIMITS["check1"] and ch["check2"] <= LIMITS["check2"]):
        bad.append("G1 check 1 or 2")
    if ch["check3"] is None or not ch["check3"] <= LIMITS["check3"]:
        bad.append("G1 check 3")
    for fam, part in row["families"].items():
        neg = [o for o in part["omegas"] if o < 0]
        if fam == "Se":
            ok = len(neg) == 1 and abs(neg[0] - LIMITS["omega_2S"]) <= LIMITS["omega_2S_window"]
        elif fam == "Po":
            ref = part["reference"]
            ok = not neg or (len(neg) == 1 and neg[0] == ref["omega"] and abs(neg[0]) <= LIMITS["reference_omega"])
        else:
            ok = not neg
        if not ok:
            bad.append(f"G3 {fam}")
    return bad


def reference_guard(row):
    ref = row["families"]["Po"]["reference"]
    return (ref["overlap"] >= LIMITS["reference_overlap"] and abs(ref["omega"]) <= LIMITS["reference_omega"]
            and drv.PREF * abs(ref["W"]) * 3000 <= LIMITS["reference_term"])


def shape_guard(rows, parts, omega_s):
    """Guard G7 for the parts of one whole row: the list of what differs."""
    bad = []
    for name, fams in parts:
        r = rows[name]
        if (r["omega_s"], r["N_state"]) != (omega_s, STATE_N[omega_s]):
            bad.append({name: "the state"})
        for fam in fams:
            if part_shape(r, fam) != expected_shape(fam):
                bad.append({name: {fam: part_shape(r, fam)}})
    return bad


# ------------------------------------------------------------------------------------------------
# The rule
# ------------------------------------------------------------------------------------------------
def needed_rows(v_parts=V_PARTS, w_parts=W_PARTS):
    names = [n for n, _ in v_parts + w_parts]
    for _, _, row, base in DIRECTIONS + ORDER:
        names += [row, base]
    return sorted(set(names))


def needed_chains():
    names = [n for chains in TAILS.values() for n, _ in chains]
    names += [n for pair in CAPS.values() for n, _, _ in pair]
    names += [n for n, _, _ in EVEN.values()]
    return sorted(set(names))


def apply_rule(rows, c, cu, v_parts=V_PARTS, w_parts=W_PARTS, new_directions=NEW_DIRECTION_ROWS, shapes=True,
               chains=CHAINS, calibration=None):
    missing = [n for n in needed_rows(v_parts, w_parts) if n not in rows]
    missing += [f"chain {n}" for n in needed_chains() if not (pathlib.Path(chains) / f"{n}.json").exists()]
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    why = {}
    bad = {n: row_guards(rows[n]) for n in needed_rows(v_parts, w_parts)}
    bad = {n: b for n, b in bad.items() if b}
    # a NEW direction row that fails G1 or G3 is a failed measurement of that direction, not a failed value
    parts = {n for n, _ in tuple(v_parts) + tuple(w_parts)}
    failed_rows = {n: b for n, b in bad.items() if n in new_directions and n not in parts}
    bad = {n: b for n, b in bad.items() if n not in failed_rows}
    if bad:
        why["G1 or G3"] = bad
    V, W = assemble(rows, v_parts), assemble(rows, w_parts)
    noise = {}
    for name, fams in v_parts:
        for fam in fams:
            nz = rows[name]["families"][fam].get("noise")
            noise[fam] = None if nz is None else nz["rms"]["fitted_LW_G9"]
    without = [fam for fam, v in noise.items() if v is None]
    if without:
        why["G2"] = {"no check 7": without}
    elif sum(noise.values()) > LIMITS["noise"]:
        why["G2"] = noise
    if not (reference_guard(V) and reference_guard(W)):
        why["G4"] = [r["families"]["Po"]["reference"] for r in (V, W)]
    value, coef, resid = fit_row(V, c)
    if max(abs(v) for v in resid) >= LIMITS["residual"]:
        why["G5"] = resid
    dl = delta(V, c)
    if max(abs(v) for v in dl) > LIMITS["delta"]:
        why["G6"] = dl
    if shapes:
        g7 = shape_guard(rows, v_parts, 12) + shape_guard(rows, w_parts, 10)
        if g7:
            why["G7"] = g7
    e_w = est(W, c)
    budget = {"(a) the state": 2 * abs(value - e_w)}
    signed = {"V - W": value - e_w}
    not_measured = [label for label, _, row, base in DIRECTIONS if row in failed_rows or base in failed_rows]
    for label, fam, row, base in DIRECTIONS:
        if label in not_measured:
            continue
        s = drv.fitted_step(rows[row], rows[base], "LW", "G9", family=fam)
        signed[label] = s
        budget["(b) " + label] = 2 * abs(s)
    largest = max(v for k, v in budget.items() if k.startswith("(b) "))
    for label in not_measured:
        budget["(b) " + label] = 2 * largest
    for label, fam, row, base in ORDER:
        s = drv.fitted_step(rows[row], rows[base], "LW", "G9", family=fam)
        signed[label] = s
        budget["(c) " + label] = abs(s)
    tails = {fam: {f"{n} {t}": chain_tail(n, t, chains) for n, t in items} for fam, items in TAILS.items()}
    for fam, got in tails.items():
        budget[f"(d) {fam}: the second pair beyond the last power read"] = max(v["tail"] for v in got.values())
    caps = {}
    for fam, (full, capped) in CAPS.items():
        caps[fam] = cut_at(*full, folder=chains) - cut_at(*capped, folder=chains)
        budget[f"(d') {fam}: outside the caps"] = 2 * abs(caps[fam])
    even = {fam: even_scatter(n, texts, first, chains) for fam, (n, texts, first) in EVEN.items()}
    for fam, got in even.items():
        budget[f"(e) {fam}: the functions of the second pair"] = got["term"]
    forms = variants(V, c)
    cal = calibration if calibration is not None else json.loads((HERE / "el3_p_estimator_test.json").read_text())
    kappa = max(abs(r["LW on G9 minus exact"] / r["LW on G9 p"]) for r in cal.values())
    he_u = float(json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]["E_L3"]["u"])
    rho = el3_tail.rho(c["B3"])
    budget.update({
        "(f) forms and grids": max(forms.values()) - min(forms.values()),
        "(g) constants": sum(abs(est(V, moved(c, n, cu[n])) - value) for n in ("A3", "B3", "C3", "D3")),
        "(h) E_L3(He+)": rho * he_u,
        "(n) the noise of the source vectors": sum(v for v in noise.values() if v is not None),
        "(t) estimator on the exactly known case": kappa * max(abs(coef[1]), P_FLOOR)})
    j7, j6 = c5(V, c), c5(V, c, drop_last=True)
    out = {"value": None if why else value, "u": None if why else sum(budget.values()), "est_V": value,
           "sum_of_budget": sum(budget.values()), "budget": budget, "steps_signed": signed, "forms": forms,
           "fit_LW_on_G9": {"coefficients E, p, q, s, m": coef, "residuals": resid},
           "tails": tails, "outside_the_caps_signed": caps, "even_scatter": even,
           "directions_not_measured": {"terms set to twice the largest measured term of (b)": not_measured,
                                       "rows that failed G1 or G3": failed_rows},
           "exact_case": {"kappa": kappa, "p_floor": P_FLOOR, "p_of_V": coef[1],
                          "cases_p": {k: r["LW on G9 p"] for k, r in cal.items()}},
           "noise_of_V_by_family": noise, "est_W": e_w,
           "E0_of_V": {str(K): e0(V, K, c) for K in sorted({k for g in GRIDS.values() for k in g})},
           "G6_delta_at_300_1000_3000": dl,
           "reference_state": {"V": V["families"]["Po"]["reference"], "W": W["families"]["Po"]["reference"]},
           "check_C5_joint_reported": {n: {"fit_minus_exact": j7[n], "six_terms": j6[n]} for n in "ABCD"},
           "checks": {"V": drv.checks(V), "W": drv.checks(W)},
           "closure_A3_of_V": V["closure"]["A3"], "moment_A3_of_V_state": V["moments"]["A3"],
           "label": "estimate; rule E3P of el3_p_rule.py (see the rule's list of what its u does not cover)"}
    if why:
        out["why"] = why
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    ap.add_argument("--smoke", action="store_true", help="SEEN rows in place of V and W; prints no number")
    args = ap.parse_args()
    rows = load_rows()
    c, cu = drv.constants()
    if args.smoke:
        res = apply_rule(rows, c, cu, v_parts=SMOKE_V, w_parts=SMOKE_W, shapes=False)
        if res.get("value") is None and "missing rows" in res.get("why", {}):
            print("smoke run: rows missing:", res["why"]["missing rows"])
            return
        print("smoke run on seen rows: the code ran; fields:", sorted(k for k in res if k != "why"))
        return
    res = apply_rule(rows, c, cu)
    show = {k: v for k, v in res.items() if k not in ("E0_of_V", "checks")}
    print(json.dumps(show, indent=1))
    if args.out:
        out = {"state": "2^3P", "quantity": "E_L3 (alpha^7 m; YPP18 label eqL3)", "rule": res,
               "rows_needed": needed_rows(), "chains_needed": needed_chains(), "V_parts": V_PARTS, "W_parts": W_PARTS,
               "constants": c, "constants_u": cu, "rho": el3_tail.rho(c["B3"]), "E_L3_He+": float(el3_tail.el3_hydrogen()),
               "limits": LIMITS, "seen_terms_before_the_push": SEEN_TERMS}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
