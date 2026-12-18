#!/usr/bin/env python3
"""restrict_unmerged.py <unmerged.mtz> <reference.mtz> <out.mtz>

Keep only the observations of <unmerged.mtz> whose unique reflection (Laue-group ASU, Friedel
mates merged) is present in <reference.mtz>. The reference files in data/reference_hkl/ hold only
the H K L of the unique reflections kept by the established processing, so that a lawless run can
be compared with it at matched completeness ("lawless, matched" in the comparison tables)."""
import sys

import gemmi
import numpy as np


def asu_keys(mtz):
    d = np.array(mtz.array, copy=True)
    hkl = d[:, :3].astype(np.int32)
    asu = gemmi.ReciprocalAsu(mtz.spacegroup)
    ops = mtz.spacegroup.operations()
    return [tuple(asu.to_asu(list(map(int, x)), ops)[0]) for x in hkl], d


src = gemmi.read_mtz_file(sys.argv[1])
ref = gemmi.read_mtz_file(sys.argv[2])
if src.spacegroup.number != ref.spacegroup.number:
    sys.exit("space groups differ: %s vs %s" % (src.spacegroup.hm, ref.spacegroup.hm))
kr, _ = asu_keys(ref)
keep_set = set(kr)
ks, d = asu_keys(src)
keep = np.array([k in keep_set for k in ks])
src.set_data(d[keep])
src.write_to_file(sys.argv[3])
print("%s: kept %d of %d observations (%d of %d unique in reference)"
      % (sys.argv[3], keep.sum(), len(keep), len(set(k for k, x in zip(ks, keep) if x)), len(keep_set)))
