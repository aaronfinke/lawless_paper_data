#!/usr/bin/env python3
"""Provenance of data/xylanase_umat.mtz. Needs the original PCS d*TREK files (the R0008xx
refine.head headers and the R0008xxi.ref reflection lists, paths L and P below), which are not in
this archive; data/xylanase_umat.mtz is its output.

Write real orientation matrices into the batch headers of the PCS xylanase unmerged MTZ.

laue_to_mtz.py left every batch with a zero UMAT, so lawless cannot form s2 and SECONDARY /
ABSORPTION have nothing to work with. For each frame (batch b = frame b of Laue_Norm/laue.sh):

  lab-frame reciprocal matrix   A = G U B           (d*TREK frame; s = A h)
    U = R(z, o3) R(y, o2) R(x, o1)                  CRYSTAL_ORIENT_ANGLES of R0008xxrefine.head
    G = R(v1, omega) R(v2, chi) R(v3, phi)          CRYSTAL_GONIO_VECTORS, gonio values of the .ref rows
    beam travels along -z (SOURCE_VECTORS 0 0 1 points to the source)
  This convention is the only one of 64 tried (dtrek_convention.py) that puts every reflection in
  diffraction at its own fCalwavelength (median relative error 1e-4, next best 0.39).

  Cambridge frame (beam along +x): M maps d*TREK (0,0,-1) -> (1,0,0) and (1,0,0) -> (0,0,1).
  UMAT (MOSFLM) = M A B_mosflm^-1, written column-major; phi = 0 (each frame a still), source
  (-1,0,0) toward the source, as add_umat.py does for HEWL. A ROT column of 0 is added: lawless
  refuses SECONDARY/ABSORPTION without one. Batch wavelength = median LAMBDA of
  the frame (the file had 0): used only by the AIMLESS-behaviour ablation (lawless-0.1.8-s2batch).

The output is checked: original hkl (from M/ISYM) with UMAT must give the LAMBDA column.
  add_umat_dtrek.py in.mtz out.mtz
"""
import re, sys
import gemmi
import numpy as np

L = "/Volumes/Finke_NMX/PCS Data/Xylanase/Laue_Norm"
P = "/Volumes/Finke_NMX/PCS Data/Xylanase/PCS_Images"
src, out = sys.argv[1:]

def rot(v, a):
    v = np.asarray(v, float); v = v / np.linalg.norm(v); a = np.radians(a)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + np.sin(a) * K + (1 - np.cos(a)) * K @ K

M = np.array([[0, 0, -1], [0, 1, 0], [1, 0, 0]], float)
frames = [m.group(1) for l in open(L + "/laue.sh") if (m := re.match(r"\s*export\s+LAUE\d+=(\S+)i\.afout", l))]
mtz = gemmi.read_mtz_file(src)
assert len(mtz.batches) == len(frames)
a0 = np.array(mtz, copy=False); c0 = mtz.column_labels()
lam_med = {int(k): float(np.median(a0[a0[:, c0.index("BATCH")] == k, c0.index("LAMBDA")]))
           for k in np.unique(a0[:, c0.index("BATCH")])}
Bm = np.array(mtz.cell.frac.mat).T          # columns a*, b*, c*; MOSFLM B for this cell
UB = {}
for b, f in zip(mtz.batches, frames):
    assert f in b.title, (b.title, f)
    t = open(f"{P}/{f}refine.head").read()
    g = lambda k: np.array(re.search(k + r"=([^;]*);", t).group(1).split(), float)
    oa, gv, cell = g("CRYSTAL_ORIENT_ANGLES"), g("CRYSTAL_GONIO_VECTORS").reshape(3, 3), g("CRYSTAL_UNIT_CELL")
    gonio = np.loadtxt(f"{L}/{f}i.ref", skiprows=41, usecols=(17, 18, 19), max_rows=1)
    E = np.eye(3)
    U = rot(E[2], oa[2]) @ rot(E[1], oa[1]) @ rot(E[0], oa[0])
    G = rot(gv[0], gonio[0]) @ rot(gv[1], gonio[1]) @ rot(gv[2], gonio[2])
    A = M @ G @ U @ np.array(gemmi.UnitCell(*cell).frac.mat).T
    Um = A @ np.linalg.inv(Bm)
    assert np.allclose(Um @ Um.T, np.eye(3), atol=1e-4) and np.linalg.det(Um) > 0
    UB[b.number] = A
    b.wavelength = lam_med[b.number]
    fl = b.floats
    for j in range(6): fl[j] = cell[j]
    for j, v in enumerate(Um.T.ravel()): fl[6 + j] = v      # column-major
    fl[36], fl[37], fl[47] = 0.0, 0.0, 0.0                   # phistt, phiend, phirange: still
    for j in range(3):
        fl[38 + j] = (0.0, 0.0, 1.0)[j]                      # scanax
        fl[59 + j] = (0.0, 0.0, 1.0)[j]                      # e1
        fl[80 + j] = (-1.0, 0.0, 0.0)[j]                     # idealised source
        fl[83 + j] = (-1.0, 0.0, 0.0)[j]                     # source
    fl[111] = 733.0                                          # crystal-detector distance (mm)
    b.floats = fl
    ints = b.ints
    ints[15], ints[17], ints[19] = 1, 1, 1                   # jsaxs, ngonax, ndet
    b.ints = ints
    b.axes = ["PHI"]
# lawless needs a ROT column for SECONDARY/ABSORPTION (ValidScaleModel); 0 for a still
if "ROT" not in mtz.column_labels():
    arr = np.array(mtz, copy=False)
    mtz.add_column("ROT", "R", dataset_id=mtz.columns[-1].dataset_id)
    mtz.set_data(np.column_stack([arr, np.zeros(len(arr))]).astype("f4"))
mtz.write_to_file(out)

# check: lambda from UMAT and original hkl against the LAMBDA column
m = gemmi.read_mtz_file(out)
d = np.array(m, copy=False); lab = m.column_labels()
bat = d[:, lab.index("BATCH")].astype(int); lam = d[:, lab.index("LAMBDA")]
m.switch_to_original_hkl()                                   # M/ISYM -> recorded hkl
ho = np.array(m, copy=False)[:, :3]
s = np.einsum("bij,bj->bi", np.array([UB[x] for x in bat]), ho)
lp = -2 * s[:, 0] / (s * s).sum(1)                           # beam along +x
r = np.abs(lp / lam - 1)
print(f"{out}: {len(frames)} batches; lambda from UMAT vs LAMBDA: median rel err {np.median(r):.2e}, 99% {np.percentile(r, 99):.2e}")
