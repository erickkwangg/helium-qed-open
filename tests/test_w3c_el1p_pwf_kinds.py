"""W3c run 119: P_pwf's 3Pe and 3De channel kinds for rule HE2P-E1's draft (helium/checks/w3c/he_el1p_pwf_kinds.py;
NOTES.md section 135). Blind to the lead. No matrix is built: the kinds' bases are listed, and the reader runs on
section 134's stored omega_ch 2 record and on copies of it with known changes. No value of E_L1."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_pwf_kinds as K  # noqa: E402
import he_el1p_pwf_rows as W  # noqa: E402

STORED = os.path.join(W.SEP, "sep_ch2_r2xa_phi7.json")


def test_bases():
    """3S is chan_for's at extra 0 in every kind; plain is chan_for's; the set kinds are chan_for's at their extra
    with the sets appended; the sizes are those of the stored records and of section 128 at omega 4."""
    import he_2p_channels as C
    import he_2p_pwf as pw
    got = {k: K.bases_for(2, k) for k in K.KINDS}
    steep = pw.LADDERS[K.LADDER]
    for k, b in got.items():
        assert b["S"] == got["plain"]["S"], k
    for k, extra in (("plain", 0), ("x1", 1), ("x2", 2)):
        ch = C.chan_for(2, pw.SETS, extra, steep=steep)
        assert got[k]["Pe"] == list(ch["Pe"]) and got[k]["De"] == list(ch["De"])
    for k, base in (("sets", "plain"), ("sets_x1", "x1")):
        for L in ("Pe", "De"):
            n = len(got[base][L])
            assert got[k][L][:n] == got[base][L] and len(got[k][L]) > n
            assert len(set(got[k][L])) == len(got[k][L])
    sizes = {k: {L: len(v) for L, v in b.items()} for k, b in got.items()}
    assert sizes["plain"] == json.load(open(STORED, encoding="utf-8"))["channels"] == {"S": 176, "Pe": 145, "De": 417}
    assert sizes["sets"] == {"S": 176, "Pe": 175, "De": 497} and sizes["x1"] == {"S": 176, "Pe": 161, "De": 451}
    w4 = K.bases_for(4, "sets")
    assert (len(w4["Pe"]), len(w4["De"])) == (546, 1550)        # section 128's three-set and four-set bases at omega 4


def _kind(rec, kind, scale, dlim, dpe=30, dde=80):
    """A copy of rec filed as kind: every row and residue times scale, each limit plus dlim, 3Pe and 3De larger."""
    x = json.loads(json.dumps(rec))
    with mp.workdps(40):
        for r in x["rows"]:
            for u in W.PARTS:
                for key in (u, f"{u} smooth"):
                    r[key] = mp.nstr(scale * mp.mpf(r[key]), 30)
        x["residue"] = {u: mp.nstr(scale * mp.mpf(v), 30) for u, v in rec["residue"].items()}
        x["limit"] = {u: mp.nstr(mp.mpf(v) + dlim, 30) for u, v in rec["limit"].items()}
    x["channels"] = dict(rec["channels"], Pe=rec["channels"]["Pe"] + dpe, De=rec["channels"]["De"] + dde)
    x["name"] = f"kind_ch2_{kind}"
    return x


def test_read(tmp_path):
    """The reader on the stored plain record and a 'sets' copy with every row doubled and the limits moved by 0.25:
    the step is lin of the record (lin is linear), the gap's change 0.25; a kind filed twice is refused."""
    rec = json.load(open(STORED, encoding="utf-8"))
    sep, kd, sx = tmp_path / "sep", tmp_path / "kinds", tmp_path / "none"
    os.makedirs(sep)
    os.makedirs(kd)
    json.dump(rec, open(sep / "sep_ch2_r2xa_phi7.json", "w"))
    json.dump(_kind(rec, "sets", 2, mp.mpf("0.25")), open(kd / "kind_ch2_sets_phi7.json", "w"))
    lines = K.read(7, str(kd), str(sep), str(sx))
    with mp.workdps(40):
        want = mp.nstr(W.lin(rec, "B")[0] + W.lin(rec, "Q")[0], 8)
    step = [ln for ln in lines if ln.startswith("  plain -> sets")][0]
    assert f"B+Q {want}" in step and "+110 functions in 3Pe and 3De, +0 in 3S" in step
    assert "the gap's change B 0.25, A 0.25, Q 0.25" in step
    json.dump(_kind(rec, "sets", 3, 0), open(kd / "kind_ch2_sets_phi7b.json", "w"))
    os.rename(kd / "kind_ch2_sets_phi7b.json", kd / "kind_ch2_sets2_phi7.json")
    x = json.load(open(kd / "kind_ch2_sets2_phi7.json"))
    assert x["name"] == "kind_ch2_sets"         # the same kind under another file name
    with pytest.raises(SystemExit):
        K.records(7, str(kd), str(sep), str(sx))
