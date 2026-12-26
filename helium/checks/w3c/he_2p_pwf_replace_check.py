"""W3c run 89 (NOTES.md section 105): a dense build of "4 r2xa extra2" against run 87's gaps-only record of the same
basis, which it replaced in he_2p_pwf_gap_rows.json: every stored field of the rows at k = 0 and 1e4, and the fields
limit, A1 direct, E2, channels, k0, residue, N_dpsi, extra and approx, by string equality. Blind to the lead (section 0);
no value of E_L1, no QED number.

Run:  git show c50f5dc:helium/checks/w3c/he_2p_pwf_gap_rows.json > /tmp/old.json   (the file before run 89)
      python -I helium/checks/w3c/he_2p_pwf_replace_check.py /tmp/old.json helium/checks/w3c/he_2p_pwf_gap_rows.json
"""
import json
import sys

old = json.load(open(sys.argv[1]))["4 r2xa extra2"]
new = json.load(open(sys.argv[2]))["4 r2xa extra2"]
ro = {e["k"]: e for e in old["rows"]}
rn = {e["k"]: e for e in new["rows"]}
print("old nodes", sorted(ro, key=float), "new nodes", len(rn))
for k in ro:
    keys = sorted(set(ro[k]) | set(rn[k]))
    same = [key for key in keys if ro[k].get(key) == rn[k].get(key)]
    diff = [(key, ro[k].get(key), rn[k].get(key)) for key in keys if ro[k].get(key) != rn[k].get(key)]
    print(f"k {k}: equal fields {same}; different {diff}")
for f in ("limit", "A1 direct", "E2", "channels", "k0", "residue", "N_dpsi", "extra", "approx"):
    print(f, "equal" if old.get(f) == new.get(f) else ("different", old.get(f), new.get(f)))
