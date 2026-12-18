#!/usr/bin/env python3
"""summary.py <lawless.log> [...]  : one line of overall merging statistics per log.
summary.py --compare <runs_dir> <expected_dir> : the same, side by side with the expected values,
for every run that has both a log and an expected file."""
import sys
from pathlib import Path

KEYS = [("Total number of observations", "obs", "%8d"), ("Total number unique", "uniq", "%7d"),
        ("Completeness", "compl", "%6.1f"), ("Multiplicity", "mult", "%5.1f"),
        ("Mean((I)/sd(I))", "isig", "%5.1f"), ("Rpim (all I+ & I-)", "rpim", "%6.3f"),
        ("Mn(I) half-set correlation CC(1/2)", "cc", "%6.3f")]


def stats(path):
    t = Path(path).read_text(errors="replace").splitlines()
    i0 = [i for i, l in enumerate(t) if l.startswith("Summary data for")]
    if not i0:
        return None
    v = {}
    for l in t[i0[-1]:i0[-1] + 60]:
        for lab, k, _ in KEYS:
            if l.startswith(lab) and k not in v:
                v[k] = float(l[len(lab):].split()[0])
    return v


def fmt(v):
    return "  ".join((f % v[k]) if k in v else " " * len(f % 0) for _, k, f in KEYS) if v else "(no summary: failed?)"


HDR = "     obs     uniq  compl  mult  I/sd   Rpim    CC1/2"
if sys.argv[1] == "--compare":
    runs, exp = Path(sys.argv[2]), Path(sys.argv[3])
    print("%-40s %s" % ("run", HDR))
    nbad = 0
    for e in sorted(exp.rglob("*.summary")):
        rel = e.relative_to(exp).with_suffix("")
        log = runs / rel / "lawless.log"
        if not log.exists():
            continue
        a, b = stats(log), stats(e)
        same = a is not None and b is not None and all(
            k in a and k in b and abs(a[k] - b[k]) <= (0 if k in ("obs", "uniq") else 0.0015 * max(1, abs(b[k])))
            for _, k, _ in KEYS)
        nbad += not same
        print("%-40s %s\n%-40s %s   %s" % (str(rel), fmt(a), "  expected", fmt(b), "ok" if same else "DIFFERS"))
    sys.exit(1 if nbad else 0)
print("%-40s %s" % ("log", HDR))
for f in sys.argv[1:]:
    print("%-40s %s" % (f, fmt(stats(f))))
