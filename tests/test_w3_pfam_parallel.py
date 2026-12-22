"""W3 run 12: the exact 3P^e and 3D^e matrices of pfam.exact_components built on several cores are, entry
for entry, the serial ones (rational arithmetic, so the comparison is exact). Small bases; a few seconds."""
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import pfam  # noqa: E402

fs = pfam.family_set


def _equal(A, B):
    return all(A[i, j] == B[i, j] for i in range(A.nrows()) for j in range(A.ncols()))


def test_parallel_matrices_equal_the_serial_ones():
    bases = {"Pe": fs("Pe", 2, "3/5", "2") + fs("Pe", 2, "5/2", "5/2") + [e for e in fs("Pe", 2, "10", "3/5") if e[1].a <= 1],
             "D": (fs("D", 2, "3/5", "2", "11") + fs("D", 1, "2", "3/5", "11") + fs("D", 2, "5/2", "5/2", "12")
                   + [e for e in fs("D", 2, "10", "3/5", "12") if e[1].a <= 1]),
             "S": fs("S", 2, "3/5", "2")}
    for fam, basis in bases.items():
        serial = pfam.exact_components(fam, basis)
        parallel = pfam.exact_components(fam, basis, workers=2)
        assert all(_equal(a, b) for a, b in zip(serial, parallel)), fam
        assert serial[0].nrows() == len(basis)
