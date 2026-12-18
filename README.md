# lawless: data and scripts to reproduce the manuscript runs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25378727.svg)](https://doi.org/10.5281/zenodo.25378727)

Input data, *lawless* instruction decks and scripts for every *lawless* run reported in

> A. Finke, "*lawless*: wavelength normalization, scaling and merging of Laue data",
> *J. Appl. Cryst.* (submitted, manuscript ei5157).

*lawless* itself is at <https://github.com/aaronfinke/lawless>; the source archive is at
<https://doi.org/10.5281/zenodo.23929955>.

## Quick start

```bash
# lawless on PATH, or LAWLESS=/path/to/lawless
# python3 with gemmi, numpy and pandas (pip install gemmi numpy pandas), or PYTHON=/path/to/python
./reproduce.sh all          # or one study: table1_statistics, gpr_vs_chebyshev, legacy_comparison, ablation, thaumatin
./reproduce.sh compare      # overall statistics of every run next to the published values
```

Each run writes `runs/<study>/<name>/`: the deck (`lawless.inp`), the log (`lawless.log`), merged and
unmerged MTZ (`merged.mtz`, `merged_unmerged.mtz`), the XML summary and the plot files. A run whose
input is not in `data/` is skipped with a message. The whole set takes a few minutes on a laptop.

## Studies

| Study (`reproduce.sh` argument) | Manuscript | Runs |
|---|---|---|
| `table1_statistics` | Table 1 (`tab:data`): merging statistics of the optimized runs | DHFR, HEWL, CA–thio, xylanase (2.0 Å, the same deck as `legacy_comparison`), dTIM–2PG, dTIM–PGH, dMPro–KB5 |
| `gpr_vs_chebyshev` | Table `tab:gprcheb`, Fig. `fig:lambda_norm` | the same seven with Chebyshev instead of GPR normalization |
| `legacy_comparison` | Table `tab:legacy`; the *lawless* data of Table `tab:domit` | xylanase (2.0 Å; also with negative intensities set to 0), dTIM–2PG, dTIM–PGH, dMPro–KB5; matched-completeness subsets; common merging pass |
| `ablation` | Table `tab:ablation` | xylanase and dTIM–PGH: final deck and nine one-factor variants each; xylanase secondary-beam geometry (three runs) |
| `thaumatin` | Table `tab:thaumatin` (monochromatic regression test) | *lawless* and CCP4 *aimless*, default settings |

The HEWL anomalous analysis (`tab:hewl_anom`) uses the `table1_statistics/hewl_1118` run.

### Details

- **legacy_comparison.** After the *lawless* runs, the unmerged output of each is restricted to
  the unique reflections kept by the established processing (`scripts/restrict_unmerged.py`, with the
  reflection lists in `data/reference_hkl/`). These are the "matched" rows. The full and
  matched data are then merged by one common pass (`score()` in `reproduce.sh`: `ONLYMERGE`, no
  outlier rejection, σ as written by the scaling run, fixed resolution limits). The statistics in
  `tab:legacy` come from that pass (`runs/legacy_comparison/score/`). dMPro–KB5 statistics are
  from its own run. The statistics of the established processing are not reproduced here: they
  come from the published data or from the original programs (*LSCALE*, *LAUENORM*, *SCALA*).
- **ablation.** Each variant changes one instruction of the final deck (`*_base.inp`); compare a
  variant's deck with the base deck to see the change. `*_clip` runs on the input with every
  negative intensity set to 0. `*_e3` is not a scaling run. The scaled observations of `*_base`
  are each given back their input σ, put on the same scale (`scripts/inputsig.py`), and merged with
  no rejection and no error model (`decks/ablation/*_e3.inp`).
- **ablation, secondary-beam geometry** (rows "Secondary-beam geometry" and footnote h of
  `tab:ablation`). `xylanase_s2off` (`SECONDARY 0`), `xylanase_abs4` (`ABSORPTION 4`, s2 from each
  observation's wavelength) and `xylanase_abs4_batch` (the same, s2 from the batch wavelength, as
  *AIMLESS* does) run on `xylanase_umat.mtz`. The differences in the table are from
  `xylanase_s2off`, not `xylanase_base`. `xylanase_abs4_batch` needs *lawless* built with
  `patches/lawless-0.1.8-s2batch.patch` (one line); set `LAWLESS_S2BATCH` to it, otherwise the run
  is skipped.
- **Maps.** The omit maps, refinements and D-site peak heights (`tab:domit`, `tab:ablation`) are not
  scripted here. They use *phenix* 1.19.2 (`phenix.maps`, `phenix.refine`) on the merged output with
  the deposited models; see the Methods section of the paper.

## Data

`data/` holds the unmerged, unscaled input of every run: one MTZ per data set, as *lawless* reads it.

| File | Data set | Instrument | Source | Notes |
|---|---|---|---|---|
| `ca_thio.mtz` | hCAII with thiophene inhibitor | PCS (LANSCE), neutron | S. Z. Fisher, unpublished | *d*TREK* (PCS) integration |
| `xylanase.mtz` | XynII N44D (PDB 4XPV) | PCS (LANSCE), neutron | Wan *et al.* (2015) | the 24 *d*TREK* `.ref` files, negative intensities kept |
| `xylanase_negzero.mtz` | the same | | | the `.afout` input *LAUENORM* read: every negative intensity set to 0 |
| `xylanase_umat.mtz` | the same | | | `xylanase.mtz` with per-frame orientation matrices, frame-median batch wavelength and ROT = 0 (secondary-beam runs only); made by `scripts/add_umat_dtrek.py` from the *d*TREK* headers, which are not included |
| `dtim_2pg.mtz` | perdeuterated TIM + 2PG | LADI-III (ILL), neutron | Kelpsas *et al.* (2019) | *LAUEGEN* integration, 49 images, spatial overlaps kept |
| `dtim_pgh.mtz` | perdeuterated TIM + PGH | LADI-III (ILL), neutron | Kelpsas *et al.* (2019) | *LAUEGEN* integration, 41 images, spatial overlaps kept |
| `dtim_pgh_negzero.mtz` | the same | | | every negative intensity set to 0 (ablation only) |
| `dmpro_kb5.mtz` | perdeuterated MPro–KB5 | MaNDi (SNS), neutron | Bhandari *et al.* (2026) | *Mantid* integration; space group relabelled C2 → I2 (same cell, as published), lattice absences removed |
| `dhfr_1117.mtz` | DHFR | BioCARS (APS), X-ray pink beam | SBGrid 1117 | **not included yet**; see below |
| `hewl_1118.mtz` | HEWL | BioCARS (APS), X-ray pink beam | SBGrid 1118 | **not included yet**; see below |
| `thaumatin.mtz` | thaumatin | BioMAX (MAX IV), monochromatic | this work | **not included yet**; XDS → *POINTLESS* |

`data/reference_hkl/*_established.mtz` lists the unique reflections (H, K, L only, Laue-group
asymmetric unit) of the established processing of each neutron data set: *LSCALE*+*SCALA* (dTIM),
*LAUENORM*+*SCALA* (xylanase) and *LAUENORM* (dMPro–KB5). It has no intensities. It is used only to
form the matched-completeness subsets.

`SHA256SUMS` lists checksums of every data file.

## Expected results

`expected/<study>/<name>.summary` is the overall-statistics block of the log of each run as reported
in the paper. `./reproduce.sh compare` prints observations, unique reflections, completeness,
multiplicity, ⟨I/σ(I)⟩, R_pim and CC½ for each finished run next to the expected values. It flags
any difference larger than rounding.

## Versions

The paper reports *lawless* 0.1.8 (release tag `v0.1.8`), the recommended version. The runs were
first made with 0.1.6 (commit d7e5fbf). Two used patched builds, both included in 0.1.7: the DHFR
variants (fix `2de7723`, GP curve applied when no scale parameter can be refined) and the reporting
of the refined Chebyshev coefficients in `gpr_vs_chebyshev` (`67b0bb3`, which affects the log only).
0.1.8 adds one fix, to `SDCORRECTION ... SDLAMBDA`, which no deck here uses. Its output is otherwise
identical to 0.1.7. The three secondary-beam ablation runs were made with 0.1.8 directly (commit
`e0b78a7`, "Release 0.1.8"; `xylanase_abs4_batch` with the patch in `patches/`).

### Reproducibility check

With *lawless* 0.1.8 (release tag `v0.1.8`, built from source on macOS) and CCP4 9 *aimless*,
`./reproduce.sh all` ran all 48 runs: the 42 whose input is included, and the DHFR, HEWL and
thaumatin runs (6) from the original files. The three secondary-beam runs, added in v1.2, were
checked the same way (`./reproduce.sh ablation compare`: all 23 ablation runs agree), and their
merged intensities are identical to the runs reported in the paper. `./reproduce.sh compare` agreed with the published
values for every one of them: observations, unique reflections, completeness, multiplicity,
⟨I/σ(I)⟩, R_pim and CC½. The merged output of the 15 runs compared file by file with the original
0.1.6 runs (Table 1, GPR vs Chebyshev and legacy comparison neutron runs) is bit-identical for 14.
In the xylanase Chebyshev run the intensities differ in the last bits of the float (at most 0.004).
Two runs of the same 0.1.8 build differ in the same way, so this is not a version difference.

## Licence and use

Archived on Zenodo: <https://doi.org/10.5281/zenodo.25378727> (all versions; v1.0 is
<https://doi.org/10.5281/zenodo.25378728>).

Released under the BSD 3-Clause licence (`LICENSE`), the same as *lawless*.

The neutron data were provided by the groups named above for this comparison. Please cite the
original publications (and, for CA–thio, contact S. Z. Fisher) before using them for anything else.
