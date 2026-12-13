"""Regression checks of the committed H3 results (helium/checks/h3/*.json); exploratory (D-003)."""

import json
import pathlib
from decimal import Decimal

import pytest

H3 = pathlib.Path(__file__).resolve().parent.parent / "helium" / "checks" / "h3"
# Aznabaev, Bekbaev and Korobov 2018, arXiv:1810.11288, table 'energies' (p.tex lines 259 and 265).
REF = {"2^3S": Decimal("-2.17522937823679130573897827820681125"),
       "2^3P": Decimal("-2.13316419077928320514699276380")}
FILES = {"2^3S": "results_23S.json", "2^3P": "results_23P.json"}


@pytest.mark.parametrize("state", ["2^3S", "2^3P"])
def test_energy_matches_reference_to_ten_digits(state):
    runs = json.loads((H3 / FILES[state]).read_text())["runs"]
    energies = [Decimal(r["exact"]["E"]) for r in runs]
    assert all(e > REF[state] for e in energies)            # variational upper bounds
    assert all(a >= b for a, b in zip(energies, energies[1:]))  # monotone in Ω
    assert abs(energies[-1] - REF[state]) < Decimal("2e-11")   # 10+ significant digits


def test_assembly_summary():
    out = json.loads((H3 / "assemble_h3.json").read_text())
    for state in ("2^3S", "2^3P"):
        ops = out[state]["operators"]
        # every E_exch operator except Q63 rounds to PYP21 Table 4 or is within its last digits
        for op, row in ops.items():
            if op == "Q63":
                assert abs(row["diff"]) > 0.01
            else:
                assert abs(row["diff"]) < 5e-5, op
        # E_exch differs from PYP21 Table 5 by less than 0.003 alpha^7 m (the Q63 effect)
        assert abs(out[state]["E_exch_ours"] - float(out[state]["E_exch_table5"])) < 3e-3
