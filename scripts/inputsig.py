#!/usr/bin/env python3
"""inputsig.py <unmerged_out.mtz> <hklin.mtz> <lorentz_power|none> <out.mtz>

E3 helper: give each scaled observation of a lawless run its *input* sigma instead of the
error-model-corrected one, so that a later ONLYMERGE pass (SDCORRECTION NOREFINE 1 0 0) merges
data that were scaled (and outlier-tested) with the refined error model but carry the input sigmas.

Observations are matched on (H, K, L, M/ISYM, BATCH, LAMBDA to 1e-4 A); the key is unique in
both files and every output observation must match. The input sigma is put on the output scale
with the same factors lawless applied to I:
    sigma' = sigma_in * L * SCALEUSED,   L = sin^2(theta) / lambda^p  (LORENTZ p), else L = 1
(mtz_unmerge_io.cpp applies L to I and sigma on input; I_out = I_in * L * SCALEUSED, checked
below on the strong observations.)"""
import sys

import gemmi
import numpy as np
import pandas as pd

fout, fin, lp, fnew = sys.argv[1:5]
mo, mi = gemmi.read_mtz_file(fout), gemmi.read_mtz_file(fin)
do = pd.DataFrame(np.array(mo.array, copy=True), columns=mo.column_labels())
di = pd.DataFrame(np.array(mi.array, copy=True), columns=mi.column_labels())[
    ["H", "K", "L", "M/ISYM", "BATCH", "LAMBDA", "I", "SIGI"]]
key = ["H", "K", "L", "M/ISYM", "BATCH", "LR"]
for d in (do, di):
    d["LR"] = d.LAMBDA.round(4)
    if d.duplicated(key).any():
        sys.exit("duplicate match keys")
m = do.reset_index().merge(di.drop(columns="LAMBDA"), on=key, how="left", suffixes=("", "_in"))
if m.SIGI_in.isna().any():
    sys.exit(f"{int(m.SIGI_in.isna().sum())} output observations have no input match")
m = m.sort_values("index")

if lp == "none":
    lor = np.ones(len(m))
else:
    s = mo.cell.calculate_1_d2_array(m[["H", "K", "L"]].to_numpy().astype(int))
    lor = (0.5 * m.LAMBDA.to_numpy()) ** 2 * s / m.LAMBDA.to_numpy() ** float(lp)
f = lor * m.SCALEUSED.to_numpy()

strong = (m.I_in.abs() > 5 * m.SIGI_in).to_numpy()
chk = np.median(m.I.to_numpy()[strong] / (m.I_in.to_numpy()[strong] * f[strong]))
print(f"matched {len(m)} / {len(do)}; median I_out/(I_in*L*SCALEUSED) on strong obs = {chk:.5f}")
if abs(chk - 1) > 1e-3:
    sys.exit("scale reconstruction failed")

newsig = m.SIGI_in.to_numpy() * f
r = m.SIGI.to_numpy() / newsig
print(f"sigma_corrected / sigma_input: median {np.median(r):.3f}, 5-95% {np.percentile(r, 5):.3f}-{np.percentile(r, 95):.3f}")

arr = np.array(mo.array, copy=True)
arr[:, mo.column_labels().index("SIGI")] = newsig
mo.set_data(arr)
mo.history += ["inputsig.py: SIGI replaced by input sigma * Lorentz * SCALEUSED"]
mo.write_to_file(fnew)
