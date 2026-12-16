#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  baseline_stage0.sh run
  baseline_stage0.sh check

Environment overrides:
  KOMODO_BIN                     Path to komodo executable (default: build/komodo)
  BASELINE_STAGE0_ARTIFACT_DIR   Output directory (default: /tmp/komodo_stage0_XXXXXXXX)
  BASELINE_STAGE0_CASES          Comma-separated subset (IAEA3Ds,A1t_coarse,A1,A2,adjoint,BIBLIS,PNM,depletion_short), default all

  BASELINE_STAGE0_EXPECT_IAEA3DS_KEFF
  BASELINE_STAGE0_EXPECT_A1_BORON
  BASELINE_STAGE0_EXPECT_A1_KEFF
  BASELINE_STAGE0_EXPECT_A1T_COARSE_PEAK_STEP
  BASELINE_STAGE0_EXPECT_A1T_COARSE_PEAK_REL_POWER
  BASELINE_STAGE0_EXPECT_A1T_COARSE_FINAL_STEP
  BASELINE_STAGE0_EXPECT_A1T_COARSE_FINAL_TIME
  BASELINE_STAGE0_EXPECT_A1T_COARSE_FINAL_REACT
  BASELINE_STAGE0_EXPECT_A1T_COARSE_FINAL_REL_POWER
  BASELINE_STAGE0_EXPECT_A1T_COARSE_AVG_FUEL_TEMP
  BASELINE_STAGE0_EXPECT_A1T_COARSE_MAX_FUEL_TEMP
  BASELINE_STAGE0_EXPECT_A1T_COARSE_AVG_MOD_TEMP
  BASELINE_STAGE0_EXPECT_A1T_COARSE_MAX_MOD_TEMP
  BASELINE_STAGE0_EXPECT_A1T_COARSE_OUTLET_MOD_TEMP
  BASELINE_STAGE0_EXPECT_A1T_COARSE_AVG_MOD_DENS
  BASELINE_STAGE0_EXPECT_A1T_COARSE_OUTLET_MOD_DENS
  BASELINE_STAGE0_EXPECT_A2_BORON
  BASELINE_STAGE0_EXPECT_A2_KEFF
  BASELINE_STAGE0_EXPECT_ADJOINT_KEFF
  BASELINE_STAGE0_EXPECT_BIBLIS_KEFF
  BASELINE_STAGE0_EXPECT_PNM_KEFF
  BASELINE_STAGE0_EXPECT_DEPL_FIRST_BORON
  BASELINE_STAGE0_EXPECT_DEPL_FIRST_AVG_BU
  BASELINE_STAGE0_EXPECT_DEPL_FINAL_STEP
  BASELINE_STAGE0_EXPECT_DEPL_FINAL_DAYS
  BASELINE_STAGE0_EXPECT_DEPL_FINAL_BORON
  BASELINE_STAGE0_EXPECT_DEPL_FINAL_AVG_BU
  BASELINE_STAGE0_EXPECT_DEPL_FINAL_MAX_BU

  BASELINE_STAGE0_TOL_KEFF
  BASELINE_STAGE0_TOL_SEARCH_KEFF  (final keff of the A1 and A2 critical boron searches)
  BASELINE_STAGE0_TOL_BORON
  BASELINE_STAGE0_TOL_REACTIVITY
  BASELINE_STAGE0_TOL_REL_POWER
  BASELINE_STAGE0_TOL_DEPL_BORON   (boron of the last depletion interval)
  BASELINE_STAGE0_TOL_BURNUP       (core-average and maximum burnup, MWd/kgHM)
EOF
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="${SCRIPT_DIR}"
KOMODO_BIN="${KOMODO_BIN:-${ROOT_DIR}/build/komodo}"

if [[ ! -x "${KOMODO_BIN}" ]]; then
  echo "ERROR: KOMODO executable not found or not executable: ${KOMODO_BIN}" >&2
  exit 2
fi

if [[ -n "${BASELINE_STAGE0_ARTIFACT_DIR:-}" ]]; then
  ARTIFACT_DIR="${BASELINE_STAGE0_ARTIFACT_DIR}"
else
  ARTIFACT_DIR="$(mktemp -d /tmp/komodo_stage0_XXXXXXXX)"
fi

RUN_DIR="${ARTIFACT_DIR}/run"
METRICS_FILE="${ARTIFACT_DIR}/metrics.tsv"
CASES="${BASELINE_STAGE0_CASES:-IAEA3Ds,A1t_coarse,A1,A2,adjoint,BIBLIS,PNM,depletion_short}"

expect_iaea3ds_keff="${BASELINE_STAGE0_EXPECT_IAEA3DS_KEFF:-1.029082}"
expect_a1_boron="${BASELINE_STAGE0_EXPECT_A1_BORON:-560.53}"
expect_a1_keff="${BASELINE_STAGE0_EXPECT_A1_KEFF:-1.00000}"
expect_a1t_coarse_peak_step="${BASELINE_STAGE0_EXPECT_A1T_COARSE_PEAK_STEP:-134}"
expect_a1t_coarse_peak_rel_power="${BASELINE_STAGE0_EXPECT_A1T_COARSE_PEAK_REL_POWER:-8.2413E-01}"
expect_a1t_coarse_final_step="${BASELINE_STAGE0_EXPECT_A1T_COARSE_FINAL_STEP:-280}"
expect_a1t_coarse_final_time="${BASELINE_STAGE0_EXPECT_A1T_COARSE_FINAL_TIME:-5.000}"
expect_a1t_coarse_final_react="${BASELINE_STAGE0_EXPECT_A1T_COARSE_FINAL_REACT:-0.3556}"
expect_a1t_coarse_final_rel_power="${BASELINE_STAGE0_EXPECT_A1T_COARSE_FINAL_REL_POWER:-1.9809E-01}"
expect_a1t_coarse_avg_fuel_temp="${BASELINE_STAGE0_EXPECT_A1T_COARSE_AVG_FUEL_TEMP:-597.5}"
expect_a1t_coarse_max_fuel_temp="${BASELINE_STAGE0_EXPECT_A1T_COARSE_MAX_FUEL_TEMP:-940.5}"
expect_a1t_coarse_avg_mod_temp="${BASELINE_STAGE0_EXPECT_A1T_COARSE_AVG_MOD_TEMP:-563.0}"
expect_a1t_coarse_max_mod_temp="${BASELINE_STAGE0_EXPECT_A1T_COARSE_MAX_MOD_TEMP:-581.1}"
expect_a1t_coarse_outlet_mod_temp="${BASELINE_STAGE0_EXPECT_A1T_COARSE_OUTLET_MOD_TEMP:-566.3}"
expect_a1t_coarse_avg_mod_dens="${BASELINE_STAGE0_EXPECT_A1T_COARSE_AVG_MOD_DENS:-746.2}"
expect_a1t_coarse_outlet_mod_dens="${BASELINE_STAGE0_EXPECT_A1T_COARSE_OUTLET_MOD_DENS:-739.8}"
expect_a2_boron="${BASELINE_STAGE0_EXPECT_A2_BORON:-1154.05}"
expect_a2_keff="${BASELINE_STAGE0_EXPECT_A2_KEFF:-1.00000}"
expect_adjoint_keff="${BASELINE_STAGE0_EXPECT_ADJOINT_KEFF:-1.029090}"
expect_biblis_keff="${BASELINE_STAGE0_EXPECT_BIBLIS_KEFF:-1.025119}"
expect_pnm_keff="${BASELINE_STAGE0_EXPECT_PNM_KEFF:-1.029604}"
expect_depl_first_boron="${BASELINE_STAGE0_EXPECT_DEPL_FIRST_BORON:-376.435}"
expect_depl_first_avg_bu="${BASELINE_STAGE0_EXPECT_DEPL_FIRST_AVG_BU:-9.9230}"
expect_depl_final_step="${BASELINE_STAGE0_EXPECT_DEPL_FINAL_STEP:-3}"
expect_depl_final_days="${BASELINE_STAGE0_EXPECT_DEPL_FINAL_DAYS:-32.000}"
expect_depl_final_boron="${BASELINE_STAGE0_EXPECT_DEPL_FINAL_BORON:-219.932}"
expect_depl_final_avg_bu="${BASELINE_STAGE0_EXPECT_DEPL_FINAL_AVG_BU:-10.9245}"
expect_depl_final_max_bu="${BASELINE_STAGE0_EXPECT_DEPL_FINAL_MAX_BU:-22.8736}"

tol_keff="${BASELINE_STAGE0_TOL_KEFF:-5e-6}"
# Critical boron searches stop at |keff - 1| < 1e-5 and print keff with 5 decimals, so their
# final keff may be anywhere in 0.99999..1.00001 depending on compiler and CPU round-off.
tol_search_keff="${BASELINE_STAGE0_TOL_SEARCH_KEFF:-1.5e-5}"
tol_boron="${BASELINE_STAGE0_TOL_BORON:-0.10}"
tol_reactivity="${BASELINE_STAGE0_TOL_REACTIVITY:-5e-4}"
tol_rel_power="${BASELINE_STAGE0_TOL_REL_POWER:-1e-2}"
# Each depletion interval starts with a critical boron search, so search round-off carries
# through the burnup history; these are looser than the single-search tolerances.
tol_depl_boron="${BASELINE_STAGE0_TOL_DEPL_BORON:-0.5}"
tol_burnup="${BASELINE_STAGE0_TOL_BURNUP:-1e-3}"

run_stage0() {
  mkdir -p "${RUN_DIR}"

  if [[ "${CASES}" == *"IAEA3Ds"* ]]; then
    cp "${ROOT_DIR}/smpl/static/IAEA3Ds" "${RUN_DIR}/IAEA3Ds"
    "${KOMODO_BIN}" "${RUN_DIR}/IAEA3Ds" > "${RUN_DIR}/IAEA3Ds.stdout" 2>&1
  fi

  if [[ "${CASES}" == *"A1t_coarse"* ]]; then
    cp "${ROOT_DIR}/smpl/transient/NEACRP/A1t_coarse" "${RUN_DIR}/A1t_coarse"
    "${KOMODO_BIN}" "${RUN_DIR}/A1t_coarse" > "${RUN_DIR}/A1t_coarse.stdout" 2>&1
  fi

  # NEACRP inputs refer to card files relative to the repository root; KOMODO resolves
  # them from the working directory, so make them absolute for runs from any directory.
  if [[ "${CASES}" == *"A1"* ]]; then
    sed "s#FILE smpl/#FILE ${ROOT_DIR}/smpl/#g" \
      "${ROOT_DIR}/smpl/static/NEACRP/A1" > "${RUN_DIR}/A1"
    "${KOMODO_BIN}" "${RUN_DIR}/A1" > "${RUN_DIR}/A1.stdout" 2>&1
  fi

  if [[ "${CASES}" == *"A2"* ]]; then
    sed "s#FILE smpl/#FILE ${ROOT_DIR}/smpl/#g" \
      "${ROOT_DIR}/smpl/static/NEACRP/A2" > "${RUN_DIR}/A2"
    "${KOMODO_BIN}" "${RUN_DIR}/A2" > "${RUN_DIR}/A2.stdout" 2>&1
  fi

  if [[ "${CASES}" == *"adjoint"* ]]; then
    cp "${ROOT_DIR}/smpl/static/adjoint" "${RUN_DIR}/adjoint"
    "${KOMODO_BIN}" "${RUN_DIR}/adjoint" > "${RUN_DIR}/adjoint.stdout" 2>&1
  fi

  if [[ "${CASES}" == *"BIBLIS"* ]]; then
    cp "${ROOT_DIR}/smpl/static/BIBLIS" "${RUN_DIR}/BIBLIS"
    "${KOMODO_BIN}" "${RUN_DIR}/BIBLIS" > "${RUN_DIR}/BIBLIS.stdout" 2>&1
  fi

  if [[ "${CASES}" == *"PNM"* ]]; then
    cp "${ROOT_DIR}/smpl/static/PNM" "${RUN_DIR}/PNM"
    "${KOMODO_BIN}" "${RUN_DIR}/PNM" > "${RUN_DIR}/PNM.stdout" 2>&1
  fi

  # Short APR1400 cycle 2: %REFU shuffles the committed end-of-cycle-1 core (CYCLE1.cyl),
  # %DEPL runs three intervals and %CYCL writes a new cycle file. Paths are made absolute.
  if [[ "${CASES}" == *"depletion_short"* ]]; then
    rm -f "${RUN_DIR}/depletion_short.cyl"
    sed -e "s#^apr1400\.dlib#${ROOT_DIR}/smpl/depletion/apr1400.dlib#" \
        -e "s#^CYCLE1\.cyl#${ROOT_DIR}/smpl/depletion/CYCLE1.cyl#" \
        -e "s#^depletion_short\.cyl#${RUN_DIR}/depletion_short.cyl#" \
      "${ROOT_DIR}/smpl/depletion/depletion_short" > "${RUN_DIR}/depletion_short"
    "${KOMODO_BIN}" "${RUN_DIR}/depletion_short" > "${RUN_DIR}/depletion_short.stdout" 2>&1
  fi

  parse_metrics
}

parse_metrics() {
  local iaea3ds_out="${RUN_DIR}/IAEA3Ds.out"
  local a1t_coarse_out="${RUN_DIR}/A1t_coarse.out"
  local a1_out="${RUN_DIR}/A1.out"
  local a2_out="${RUN_DIR}/A2.out"
  local adjoint_out="${RUN_DIR}/adjoint.out"
  local biblis_out="${RUN_DIR}/BIBLIS.out"
  local pnm_out="${RUN_DIR}/PNM.out"
  local depl_out="${RUN_DIR}/depletion_short.out"
  local depl_cyl="${RUN_DIR}/depletion_short.cyl"

  {
    echo -e "metric\tvalue"

    if [[ -f "${iaea3ds_out}" ]]; then
      echo -e "iaea3ds_keff\t$(awk '/MULTIPLICATION EFFECTIVE \(K-EFF\)/{print $NF}' "${iaea3ds_out}" | tail -1)"
    fi

    if [[ -f "${a1_out}" ]]; then
      local a1_last_row
      a1_last_row="$(awk '
        BEGIN{flag=0}
        /Itr  Boron Conc\./{flag=1;next}
        flag && $1 ~ /^[0-9]+$/ {line=$0}
        flag && /Radial Power Distribution/{flag=0}
        END{print line}
      ' "${a1_out}")"
      echo -e "a1_final_boron\t$(awk '{print $2}' <<<"${a1_last_row}")"
      echo -e "a1_final_keff\t$(awk '{print $3}' <<<"${a1_last_row}")"
    fi

    if [[ -f "${a1t_coarse_out}" ]]; then
      local a1t_coarse_peak_row a1t_coarse_final_row
      local a1t_coarse_avg_fuel_temp a1t_coarse_max_fuel_temp
      local a1t_coarse_avg_mod_temp a1t_coarse_max_mod_temp
      local a1t_coarse_outlet_mod_temp a1t_coarse_avg_mod_dens a1t_coarse_outlet_mod_dens
      a1t_coarse_peak_row="$(awk '
        $1 ~ /^[0-9]+$/ && $2 ~ /^[0-9]+\.[0-9]+$/ && $3 ~ /^-?[0-9]+\.[0-9]+$/ && $4 ~ /^[0-9]\.[0-9]+E[+-][0-9]+$/ {
          if (!seen || ($4+0) > max) { max=$4+0; row=$0; seen=1 }
        }
        END{print row}
      ' "${a1t_coarse_out}")"
      a1t_coarse_final_row="$(awk '$1 ~ /^[0-9]+$/ {row=$0} END{print row}' "${a1t_coarse_out}")"
      a1t_coarse_avg_fuel_temp="$(awk 'match($0, /:[[:space:]]*([0-9.]+)/, m) {print m[1]; exit}' <<<"$(awk '/^  AVERAGE FUEL TEMPERATURE/{print; exit}' "${a1t_coarse_out}")")"
      a1t_coarse_max_fuel_temp="$(awk 'match($0, /:[[:space:]]*([0-9.]+)/, m) {print m[1]; exit}' <<<"$(awk '/^  MAX FUEL CENTERLINE TEMPERATURE/{print; exit}' "${a1t_coarse_out}")")"
      a1t_coarse_avg_mod_temp="$(awk 'match($0, /:[[:space:]]*([0-9.]+)/, m) {print m[1]; exit}' <<<"$(awk '/^  AVERAGE MODERATOR TEMPERATURE/{print; exit}' "${a1t_coarse_out}")")"
      a1t_coarse_max_mod_temp="$(awk 'match($0, /:[[:space:]]*([0-9.]+)/, m) {print m[1]; exit}' <<<"$(awk '/^  MAXIMUM MODERATOR TEMPERATURE/{print; exit}' "${a1t_coarse_out}")")"
      a1t_coarse_outlet_mod_temp="$(awk 'match($0, /:[[:space:]]*([0-9.]+)/, m) {print m[1]; exit}' <<<"$(awk '/^  OUTLET MODERATOR TEMPERATURE/{print; exit}' "${a1t_coarse_out}")")"
      a1t_coarse_avg_mod_dens="$(awk 'match($0, /:[[:space:]]*([0-9.]+)/, m) {print m[1]; exit}' <<<"$(awk '/^  AVERAGE MODERATOR DENSITY/{print; exit}' "${a1t_coarse_out}")")"
      a1t_coarse_outlet_mod_dens="$(awk 'match($0, /:[[:space:]]*([0-9.]+)/, m) {print m[1]; exit}' <<<"$(awk '/^  OUTLET MODERATOR DENSITY/{print; exit}' "${a1t_coarse_out}")")"
      echo -e "a1t_coarse_peak_step\t$(awk '{print $1}' <<<"${a1t_coarse_peak_row}")"
      echo -e "a1t_coarse_peak_rel_power\t$(awk '{print $4}' <<<"${a1t_coarse_peak_row}")"
      echo -e "a1t_coarse_final_step\t$(awk '{print $1}' <<<"${a1t_coarse_final_row}")"
      echo -e "a1t_coarse_final_time\t$(awk '{print $2}' <<<"${a1t_coarse_final_row}")"
      echo -e "a1t_coarse_final_reactivity\t$(awk '{print $3}' <<<"${a1t_coarse_final_row}")"
      echo -e "a1t_coarse_final_rel_power\t$(awk '{print $4}' <<<"${a1t_coarse_final_row}")"
      echo -e "a1t_coarse_avg_fuel_temp\t${a1t_coarse_avg_fuel_temp}"
      echo -e "a1t_coarse_max_fuel_temp\t${a1t_coarse_max_fuel_temp}"
      echo -e "a1t_coarse_avg_mod_temp\t${a1t_coarse_avg_mod_temp}"
      echo -e "a1t_coarse_max_mod_temp\t${a1t_coarse_max_mod_temp}"
      echo -e "a1t_coarse_outlet_mod_temp\t${a1t_coarse_outlet_mod_temp}"
      echo -e "a1t_coarse_avg_mod_dens\t${a1t_coarse_avg_mod_dens}"
      echo -e "a1t_coarse_outlet_mod_dens\t${a1t_coarse_outlet_mod_dens}"
    fi

    if [[ -f "${a2_out}" ]]; then
      local a2_last_row
      a2_last_row="$(awk '
        BEGIN{flag=0}
        /Itr  Boron Conc\./{flag=1;next}
        flag && $1 ~ /^[0-9]+$/ {line=$0}
        flag && /Radial Power Distribution/{flag=0}
        END{print line}
      ' "${a2_out}")"
      echo -e "a2_final_boron\t$(awk '{print $2}' <<<"${a2_last_row}")"
      echo -e "a2_final_keff\t$(awk '{print $3}' <<<"${a2_last_row}")"
    fi

    if [[ -f "${adjoint_out}" ]]; then
      echo -e "adjoint_keff\t$(awk '/MULTIPLICATION EFFECTIVE \(K-EFF\)/{print $NF}' "${adjoint_out}" | tail -1)"
    fi

    if [[ -f "${biblis_out}" ]]; then
      echo -e "biblis_keff\t$(awk '/MULTIPLICATION EFFECTIVE \(K-EFF\)/{print $NF}' "${biblis_out}" | tail -1)"
    fi

    if [[ -f "${pnm_out}" ]]; then
      echo -e "pnm_keff\t$(awk '/MULTIPLICATION EFFECTIVE \(K-EFF\)/{print $NF}' "${pnm_out}" | tail -1)"
    fi

    if [[ -f "${depl_out}" ]]; then
      local depl_first_row depl_last_row
      depl_first_row="$(awk '
        /^Step +Elapsed\(d\)/{flag=1;next}
        flag && $1 ~ /^[0-9]+$/ {print; exit}
      ' "${depl_out}")"
      depl_last_row="$(awk '
        /^Step +Elapsed\(d\)/{flag=1;next}
        flag && $1 ~ /^[0-9]+$/ {line=$0;next}
        flag {flag=0}
        END{print line}
      ' "${depl_out}")"
      # Burnup is reported after each interval, so the first row's average burnup includes
      # the burnup %REFU loaded from CYCLE1.cyl; a fresh core would be near 0.03 MWd/kgHM.
      echo -e "depl_first_boron\t$(awk '{print $5}' <<<"${depl_first_row}")"
      echo -e "depl_first_avg_bu\t$(awk '{print $6}' <<<"${depl_first_row}")"
      echo -e "depl_final_step\t$(awk '{print $1}' <<<"${depl_last_row}")"
      echo -e "depl_final_days\t$(awk '{print $2}' <<<"${depl_last_row}")"
      echo -e "depl_final_boron\t$(awk '{print $5}' <<<"${depl_last_row}")"
      echo -e "depl_final_avg_bu\t$(awk '{print $6}' <<<"${depl_last_row}")"
      echo -e "depl_final_max_bu\t$(awk '{print $7}' <<<"${depl_last_row}")"
      echo -e "depl_cycle_header\t$(head -1 "${depl_cyl}" 2>/dev/null | awk '{print $1}')"
      echo -e "depl_cycle_dimensions\t$(awk '/^DIMENSIONS/{$1=$1; print; exit}' "${depl_cyl}" 2>/dev/null)"
    fi
  } > "${METRICS_FILE}"

  cat <<EOF
Stage 0 run complete.
Artifacts: ${ARTIFACT_DIR}
Metrics:   ${METRICS_FILE}
EOF
}

get_metric() {
  local key="$1"
  awk -F'\t' -v k="${key}" '$1==k {print $2}' "${METRICS_FILE}"
}

assert_equal() {
  local name="$1"
  local actual="$2"
  local expected="$3"
  if [[ "${actual}" != "${expected}" ]]; then
    echo "FAIL: ${name}: actual=${actual}, expected=${expected}" >&2
    return 1
  fi
  echo "PASS: ${name}: ${actual}"
}

assert_close() {
  local name="$1"
  local actual="$2"
  local expected="$3"
  local tol="$4"
  local ok
  ok="$(awk -v a="${actual}" -v e="${expected}" -v t="${tol}" 'BEGIN {d=a-e; if (d<0) d=-d; print (d<=t) ? "1" : "0"}')"
  if [[ "${ok}" != "1" ]]; then
    echo "FAIL: ${name}: actual=${actual}, expected=${expected}, tol=${tol}" >&2
    return 1
  fi
  echo "PASS: ${name}: actual=${actual}, expected=${expected}, tol=${tol}"
}

check_stage0() {
  run_stage0

  local iaea3ds_keff a1_boron a1_keff
  local a1t_coarse_peak_step a1t_coarse_peak_relp a1t_coarse_final_step a1t_coarse_final_time a1t_coarse_final_react a1t_coarse_final_relp
  local a1t_coarse_avg_fuel_temp a1t_coarse_max_fuel_temp a1t_coarse_avg_mod_temp a1t_coarse_max_mod_temp
  local a1t_coarse_outlet_mod_temp a1t_coarse_avg_mod_dens a1t_coarse_outlet_mod_dens
  local a2_boron a2_keff
  local adjoint_keff biblis_keff pnm_keff
  local depl_first_boron depl_first_avg_bu
  local depl_final_step depl_final_days depl_final_boron depl_final_avg_bu depl_final_max_bu
  local depl_cycle_header depl_cycle_dimensions expect_depl_cycle_dimensions

  iaea3ds_keff="$(get_metric iaea3ds_keff)"
  a1_boron="$(get_metric a1_final_boron)"
  a1_keff="$(get_metric a1_final_keff)"
  a1t_coarse_peak_step="$(get_metric a1t_coarse_peak_step)"
  a1t_coarse_peak_relp="$(get_metric a1t_coarse_peak_rel_power)"
  a1t_coarse_final_step="$(get_metric a1t_coarse_final_step)"
  a1t_coarse_final_time="$(get_metric a1t_coarse_final_time)"
  a1t_coarse_final_react="$(get_metric a1t_coarse_final_reactivity)"
  a1t_coarse_final_relp="$(get_metric a1t_coarse_final_rel_power)"
  a1t_coarse_avg_fuel_temp="$(get_metric a1t_coarse_avg_fuel_temp)"
  a1t_coarse_max_fuel_temp="$(get_metric a1t_coarse_max_fuel_temp)"
  a1t_coarse_avg_mod_temp="$(get_metric a1t_coarse_avg_mod_temp)"
  a1t_coarse_max_mod_temp="$(get_metric a1t_coarse_max_mod_temp)"
  a1t_coarse_outlet_mod_temp="$(get_metric a1t_coarse_outlet_mod_temp)"
  a1t_coarse_avg_mod_dens="$(get_metric a1t_coarse_avg_mod_dens)"
  a1t_coarse_outlet_mod_dens="$(get_metric a1t_coarse_outlet_mod_dens)"
  a2_boron="$(get_metric a2_final_boron)"
  a2_keff="$(get_metric a2_final_keff)"
  adjoint_keff="$(get_metric adjoint_keff)"
  biblis_keff="$(get_metric biblis_keff)"
  pnm_keff="$(get_metric pnm_keff)"
  depl_first_boron="$(get_metric depl_first_boron)"
  depl_first_avg_bu="$(get_metric depl_first_avg_bu)"
  depl_final_step="$(get_metric depl_final_step)"
  depl_final_days="$(get_metric depl_final_days)"
  depl_final_boron="$(get_metric depl_final_boron)"
  depl_final_avg_bu="$(get_metric depl_final_avg_bu)"
  depl_final_max_bu="$(get_metric depl_final_max_bu)"
  depl_cycle_header="$(get_metric depl_cycle_header)"
  depl_cycle_dimensions="$(get_metric depl_cycle_dimensions)"
  expect_depl_cycle_dimensions="$(awk '/^DIMENSIONS/{$1=$1; print; exit}' "${ROOT_DIR}/smpl/depletion/CYCLE1.cyl")"

  assert_close "IAEA3Ds keff" "${iaea3ds_keff}" "${expect_iaea3ds_keff}" "${tol_keff}"
  assert_close "A1 final boron" "${a1_boron}" "${expect_a1_boron}" "${tol_boron}"
  assert_close "A1 final keff" "${a1_keff}" "${expect_a1_keff}" "${tol_search_keff}"

  assert_equal "A1t_coarse peak step" "${a1t_coarse_peak_step}" "${expect_a1t_coarse_peak_step}"
  assert_close "A1t_coarse peak relative power" "${a1t_coarse_peak_relp}" "${expect_a1t_coarse_peak_rel_power}" "${tol_rel_power}"
  assert_equal "A1t_coarse final step" "${a1t_coarse_final_step}" "${expect_a1t_coarse_final_step}"
  assert_close "A1t_coarse final time" "${a1t_coarse_final_time}" "${expect_a1t_coarse_final_time}" "1e-9"
  assert_close "A1t_coarse final reactivity" "${a1t_coarse_final_react}" "${expect_a1t_coarse_final_react}" "${tol_reactivity}"
  assert_close "A1t_coarse final relative power" "${a1t_coarse_final_relp}" "${expect_a1t_coarse_final_rel_power}" "${tol_rel_power}"
  assert_close "A1t_coarse average fuel temperature" "${a1t_coarse_avg_fuel_temp}" "${expect_a1t_coarse_avg_fuel_temp}" "1e-9"
  assert_close "A1t_coarse max fuel temperature" "${a1t_coarse_max_fuel_temp}" "${expect_a1t_coarse_max_fuel_temp}" "1e-9"
  assert_close "A1t_coarse average moderator temperature" "${a1t_coarse_avg_mod_temp}" "${expect_a1t_coarse_avg_mod_temp}" "1e-9"
  assert_close "A1t_coarse max moderator temperature" "${a1t_coarse_max_mod_temp}" "${expect_a1t_coarse_max_mod_temp}" "1e-9"
  assert_close "A1t_coarse outlet moderator temperature" "${a1t_coarse_outlet_mod_temp}" "${expect_a1t_coarse_outlet_mod_temp}" "1e-9"
  assert_close "A1t_coarse average moderator density" "${a1t_coarse_avg_mod_dens}" "${expect_a1t_coarse_avg_mod_dens}" "1e-9"
  assert_close "A1t_coarse outlet moderator density" "${a1t_coarse_outlet_mod_dens}" "${expect_a1t_coarse_outlet_mod_dens}" "1e-9"

  assert_close "A2 final boron" "${a2_boron}" "${expect_a2_boron}" "${tol_boron}"
  assert_close "A2 final keff" "${a2_keff}" "${expect_a2_keff}" "${tol_search_keff}"

  assert_close "Adjoint keff" "${adjoint_keff}" "${expect_adjoint_keff}" "${tol_keff}"
  assert_close "BIBLIS keff" "${biblis_keff}" "${expect_biblis_keff}" "${tol_keff}"
  assert_close "PNM keff" "${pnm_keff}" "${expect_pnm_keff}" "${tol_keff}"

  assert_close "Depletion first boron" "${depl_first_boron}" "${expect_depl_first_boron}" "${tol_depl_boron}"
  assert_close "Depletion first average burnup (after %REFU)" "${depl_first_avg_bu}" "${expect_depl_first_avg_bu}" "${tol_burnup}"
  assert_equal "Depletion final step" "${depl_final_step}" "${expect_depl_final_step}"
  assert_close "Depletion final elapsed days" "${depl_final_days}" "${expect_depl_final_days}" "1e-9"
  assert_close "Depletion final boron" "${depl_final_boron}" "${expect_depl_final_boron}" "${tol_depl_boron}"
  assert_close "Depletion final average burnup" "${depl_final_avg_bu}" "${expect_depl_final_avg_bu}" "${tol_burnup}"
  assert_close "Depletion final max burnup" "${depl_final_max_bu}" "${expect_depl_final_max_bu}" "${tol_burnup}"
  assert_equal "Depletion %CYCL file header" "${depl_cycle_header}" "KOMODO_CYCLE"
  assert_equal "Depletion %CYCL file dimensions" "${depl_cycle_dimensions}" "${expect_depl_cycle_dimensions}"

  echo "Stage 0 baseline check: PASS"
}

cmd="${1:-}"
case "${cmd}" in
  run)
    run_stage0
    ;;
  check)
    check_stage0
    ;;
  *)
    usage
    exit 1
    ;;
esac
