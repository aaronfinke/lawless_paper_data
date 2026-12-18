"""Provenance only (needs the original d*TREK files; see add_umat_dtrek.py).
Find the d*TREK orientation convention by brute force: for each candidate, the lab-frame
reciprocal vector s = G U B h must put every reflection in diffraction at its own wavelength,
lambda_pred = -2 (s0_hat . s) / |s|^2 == fCalwavelength. Prints the residual per candidate."""
import itertools, re, sys
import numpy as np
L = "/Volumes/Finke_NMX/PCS Data/Xylanase/Laue_Norm"; P = "/Volumes/Finke_NMX/PCS Data/Xylanase/PCS_Images"
def rot(v, a):
    v = np.asarray(v, float); v = v / np.linalg.norm(v); a = np.radians(a)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + np.sin(a) * K + (1 - np.cos(a)) * K @ K
def head(path):
    t = open(path).read()
    g = lambda k: np.array(re.search(k + r"=([^;]*);", t).group(1).split(), float)
    return g("CRYSTAL_ORIENT_ANGLES"), g("CRYSTAL_GONIO_VECTORS").reshape(3, 3), g("CRYSTAL_UNIT_CELL")
def bmat(c):
    a, b, cc, al, be, ga = c[0], c[1], c[2], *np.radians(c[3:])
    # orthorhombic here; general B (a* along x)
    import gemmi
    return np.array(gemmi.UnitCell(*c).frac.mat).T  # columns a*, b*, c* in Cartesian (a along x convention)
frames = [m.group(1) for l in open(L + "/laue.sh") if (m := re.match(r"\s*export\s+LAUE\d+=(\S+)i\.afout", l))]
data = {}
for f in frames:
    x = np.loadtxt(f"{L}/{f}i.ref", skiprows=41, usecols=(0, 1, 2, 17, 18, 19, 30), ndmin=2)
    data[f] = (x, *head(f"{P}/{f}refine.head"))
def lam_pred(f, osign, oorder, gsign, gorder, beam, Bt):
    x, oa, gv, cell = data[f]
    E = np.eye(3)
    Rs = [rot(E[i], osign * oa[i]) for i in range(3)]
    U = Rs[2] @ Rs[1] @ Rs[0] if oorder else Rs[0] @ Rs[1] @ Rs[2]
    B = bmat(cell); B = B.T if Bt else B
    out = np.empty(len(x))
    g0 = x[0, 3:6]
    Gs = [rot(gv[i], gsign * g0[i]) for i in range(3)]
    G = Gs[0] @ Gs[1] @ Gs[2] if gorder else Gs[2] @ Gs[1] @ Gs[0]
    s = (G @ U @ B @ x[:, 0:3].T).T
    return -2 * (s @ np.array([0, 0, beam])) / (s * s).sum(1), x[:, 6]
res = []
for c in itertools.product([1, -1], [1, 0], [1, -1], [1, 0], [1, -1], [0, 1]):
    r = np.concatenate([np.abs(p / l - 1) for p, l in (lam_pred(f, *c) for f in frames)])
    res.append((np.median(r), c))
for m, c in sorted(res)[:6]:
    print(f"median |lam_pred/lam - 1| = {m:.4f}  osign,oorder,gsign,gorder,beam,Bt = {c}")
best = sorted(res)[0][1]
for f in frames:
    p, l = lam_pred(f, *best)
    print(f, "n", len(l), "median rel err %.4f" % np.median(np.abs(p / l - 1)), "gonio", data[f][0][0][3:6])
