#!/usr/bin/env bash
# Reproduce the lawless runs of Finke, "lawless: wavelength normalization, scaling and merging of
# Laue data" (J. Appl. Cryst., ei5157).
#
#   ./reproduce.sh <study> [...]      studies: table1_statistics gpr_vs_chebyshev legacy_comparison
#                                              ablation thaumatin all
#   ./reproduce.sh compare            compare every finished run with expected/
#
# Environment (defaults in brackets):
#   LAWLESS  lawless executable          [lawless]
#   AIMLESS  CCP4 aimless executable     [aimless]   (thaumatin study only)
#   PYTHON   python with gemmi, numpy, pandas [python3] (legacy_comparison, ablation e3, compare)
#   LAWLESS_S2BATCH  lawless built with patches/lawless-0.1.8-s2batch.patch [unset: that run is skipped]
#                    (ablation xylanase_abs4_batch only)
#
# Each run writes runs/<study>/<name>/{lawless.inp,lawless.log,merged.mtz,...}. A run whose input
# file is missing from data/ is skipped with a message (see README.md, "Data").
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LAWLESS="${LAWLESS:-lawless}"
LAWLESS_S2BATCH="${LAWLESS_S2BATCH:-}"
AIMLESS="${AIMLESS:-aimless}"
PYTHON="${PYTHON:-python3}"
DATA="$HERE/data"
DECKS="$HERE/decks"
RUNS="$HERE/runs"

# Input reflection file for a deck name (decks/<study>/<name>.inp).
data_for() {
  case "$1" in
    dhfr_1117*)              echo "$DATA/dhfr_1117.mtz" ;;
    hewl_1118*)              echo "$DATA/hewl_1118.mtz" ;;
    ca_thio*)                echo "$DATA/ca_thio.mtz" ;;
    xylanase_negzero*|xylanase_clip) echo "$DATA/xylanase_negzero.mtz" ;;
    xylanase_s2off|xylanase_abs4*)   echo "$DATA/xylanase_umat.mtz" ;;
    xylanase*)               echo "$DATA/xylanase.mtz" ;;
    dtim_2pg*)               echo "$DATA/dtim_2pg.mtz" ;;
    dtim_pgh_clip)           echo "$DATA/dtim_pgh_negzero.mtz" ;;
    dtim_pgh*)               echo "$DATA/dtim_pgh.mtz" ;;
    dmpro_kb5*)              echo "$DATA/dmpro_kb5.mtz" ;;
    thaumatin*)              echo "$DATA/thaumatin.mtz" ;;
    *) echo "no input defined for $1" >&2; return 1 ;;
  esac
}

# run_deck <study> <name> <program> <hklin> [deck]
run_deck() {
  local study=$1 name=$2 prog=$3 hklin=$4 deck=${5:-$DECKS/$1/$2.inp}
  local d="$RUNS/$study/$name"
  if [[ ! -e "$hklin" ]]; then
    echo "  $study/$name: SKIPPED, input not found: ${hklin#$HERE/}"
    return 0
  fi
  mkdir -p "$d"
  cp "$deck" "$d/lawless.inp"
  echo -n "  $study/$name ... "
  if (cd "$d" && "$prog" HKLIN "$hklin" HKLOUT merged.mtz XMLOUT run.xml < lawless.inp > lawless.log 2>&1) \
     && grep -q "^Summary data for" "$d/lawless.log"; then
    echo "done"
  else
    echo "FAILED (see ${d#$HERE/}/lawless.log)"
  fi
}

run_study_decks() {   # every deck of a study, each on its own input
  local study=$1 f name
  for f in "$DECKS/$study"/*.inp; do
    name=$(basename "$f" .inp)
    [[ $study == ablation && $name == *_e3 ]] && continue   # merge-only, see ablation()
    [[ $study == ablation && $name == *_batch ]] && continue  # patched build, see ablation()
    run_deck "$study" "$name" "$LAWLESS" "$(data_for "$name")"
  done
}

# Common merging pass used for the comparison with the established processing: merge only, no
# outlier rejection, sigmas as written by the scaling run, fixed resolution limits.
score() {   # score <name> <unmerged.mtz> <RESOLUTION keyword arguments>
  local name=$1 in=$2 res=$3 d="$RUNS/legacy_comparison/score/$1"
  [[ -e "$in" ]] || { echo "  score/$name: SKIPPED, no input ${in#$HERE/}"; return 0; }
  mkdir -p "$d"
  cat > "$d/lawless.inp" <<EOF
TITLE score $name
PROBE NEUTRON QUASILAUE
ONLYMERGE
ANOMALOUS OFF
RESOLUTION $res
REJECT NONE
SDCORRECTION NOREFINE 1 0 0
OUTPUT MERGED
EOF
  echo -n "  legacy_comparison/score/$name ... "
  (cd "$d" && "$LAWLESS" HKLIN "$in" HKLOUT merged.mtz < lawless.inp > lawless.log 2>&1) && echo done || echo FAILED
}

table1_statistics() { echo "Table 1 (tab:data): merging statistics"; run_study_decks table1_statistics; }
gpr_vs_chebyshev()  { echo "GPR vs Chebyshev normalization (tab:gprcheb)"; run_study_decks gpr_vs_chebyshev; }

legacy_comparison() {
  echo "Comparison with the established processing (tab:legacy, tab:domit)"
  run_study_decks legacy_comparison
  local L="$RUNS/legacy_comparison" REF="$DATA/reference_hkl" ds
  echo "  matched completeness: lawless observations restricted to the established unique reflections"
  for ds in xylanase_d20:xylanase dtim_2pg:dtim_2pg dtim_pgh:dtim_pgh dmpro_kb5:dmpro_kb5; do
    local run=${ds%%:*} ref=${ds#*:}
    [[ -e "$L/$run/merged_unmerged.mtz" ]] || continue
    mkdir -p "$L/matched"
    "$PYTHON" -I "$HERE/scripts/restrict_unmerged.py" "$L/$run/merged_unmerged.mtz" \
      "$REF/${ref}_established.mtz" "$L/matched/${run}_matched_unmerged.mtz" | sed 's#.*/#    #'
  done
  score xylanase_d20          "$L/xylanase_d20/merged_unmerged.mtz"            "LOW 17.94 HIGH 2.0"
  score xylanase_d20_matched  "$L/matched/xylanase_d20_matched_unmerged.mtz"   "LOW 17.94 HIGH 2.0"
  score xylanase_negzero_d20  "$L/xylanase_negzero_d20/merged_unmerged.mtz"    "LOW 17.94 HIGH 2.0"
  score dtim_2pg              "$L/dtim_2pg/merged_unmerged.mtz"                "HIGH 1.70"
  score dtim_2pg_matched      "$L/matched/dtim_2pg_matched_unmerged.mtz"       "HIGH 1.70"
  score dtim_pgh              "$L/dtim_pgh/merged_unmerged.mtz"                "HIGH 1.80"
  score dtim_pgh_matched      "$L/matched/dtim_pgh_matched_unmerged.mtz"       "HIGH 1.80"
}

ablation() {
  echo "One-factor ablation (tab:ablation)"
  run_study_decks ablation
  # Secondary-beam geometry: s2 from the batch wavelength needs the patched build.
  if [[ -n "$LAWLESS_S2BATCH" ]]; then
    run_deck ablation xylanase_abs4_batch "$LAWLESS_S2BATCH" "$(data_for xylanase_abs4_batch)"
  else
    echo "  ablation/xylanase_abs4_batch: SKIPPED, set LAWLESS_S2BATCH (patches/lawless-0.1.8-s2batch.patch)"
  fi
  # e3: the base run's scaled observations, each given back its input sigma (on the same scale),
  # then merged with no rejection and no error model (decks/ablation/*_e3.inp).
  local n base lp
  for n in xylanase dtim_pgh; do
    base="$RUNS/ablation/${n}_base"
    [[ -e "$base/merged_unmerged.mtz" ]] || { echo "  ablation/${n}_e3: SKIPPED, base run missing"; continue; }
    lp=$(awk '$1=="LORENTZ"{print ($2==""?0:$2); f=1} END{if(!f) print "none"}' "$DECKS/ablation/${n}_base.inp")
    mkdir -p "$RUNS/ablation/${n}_e3"
    "$PYTHON" -I "$HERE/scripts/inputsig.py" "$base/merged_unmerged.mtz" "$(data_for "${n}_base")" "$lp" \
      "$RUNS/ablation/${n}_e3/input_sigma_unmerged.mtz" | sed 's/^/    /'
    run_deck ablation "${n}_e3" "$LAWLESS" "$RUNS/ablation/${n}_e3/input_sigma_unmerged.mtz"
  done
}

thaumatin() {
  echo "Monochromatic regression test (tab:thaumatin): lawless and CCP4 aimless, default settings"
  run_deck thaumatin thaumatin "$LAWLESS" "$(data_for thaumatin)"
  if command -v "$AIMLESS" > /dev/null; then
    run_deck thaumatin thaumatin_aimless "$AIMLESS" "$(data_for thaumatin)" "$DECKS/thaumatin/thaumatin.inp"
  else
    echo "  thaumatin/thaumatin_aimless: SKIPPED, $AIMLESS not found"
  fi
}

compare() { "$PYTHON" -I "$HERE/scripts/summary.py" --compare "$RUNS" "$HERE/expected"; }

[[ $# -gt 0 ]] || { sed -n '2,17p' "$0"; exit 1; }
command -v "$LAWLESS" > /dev/null || { echo "lawless not found: set LAWLESS=/path/to/lawless"; exit 1; }
echo "lawless: $(command -v "$LAWLESS") ($("$LAWLESS" --version 2>&1 | head -1))"
for s in "$@"; do
  case $s in
    all) table1_statistics; gpr_vs_chebyshev; legacy_comparison; ablation; thaumatin ;;
    table1_statistics|gpr_vs_chebyshev|legacy_comparison|ablation|thaumatin|compare) $s ;;
    *) echo "unknown study: $s"; exit 1 ;;
  esac
done
