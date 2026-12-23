#!/usr/bin/env bash
# ============================================================
# preflight.sh — space, file-count, memory and input checks before submit_pipeline.sh
# Run on a Pegasus2 login node:  bash preflight.sh jaGalFasc40
# Submits nothing, writes nothing, deletes nothing.
# Thresholds (override: NEED_GB=300 NEED_FILES=150000 bash preflight.sh <SPECIES>):
#   NEED_GB    Finished, uncleaned runs were 55-68 GB *compressed* (Ofav, Past, Xspp; Dec 2026).
#              The uncompressed peak was never measured, so 250 GB is a cautious guess.
#   NEED_FILES OrthoFinder writes several files per orthogroup (~18,000 orthogroups) and SignalP
#              may write one per protein. 120,000 is an estimate, not a measurement.
# Drafted with AI assistance (Claude); reviewed and run by Kevin.
# ============================================================
SPECIES="${1:?Usage: bash preflight.sh <SPECIES>}"
NEED_GB="${NEED_GB:-250}"; NEED_FILES="${NEED_FILES:-120000}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fail=0
ok()  { echo "  PASS  $*"; }
bad() { echo "  FAIL  $*"; fail=$((fail + 1)); }

echo "== inputs (${SPECIES})"
source "${SCRIPT_DIR}/run_config.sh" ""
if configure_species "${SPECIES}"; then
    n=$(grep -c '^>' "${QUERY_PROTEOME}")
    ok "proteome: ${n} proteins (${QUERY_PROTEOME})"
    d=$(grep '^>' "${QUERY_PROTEOME}" | awk '{print $1}' | sort | uniq -d | wc -l)
    (( d == 0 )) && ok "no duplicate protein IDs" || bad "${d} duplicate protein IDs"
    s=$(grep -v '^>' "${QUERY_PROTEOME}" | grep -c '[*.]')
    (( s == 0 )) && ok "no stop characters (InterProScan rejects *)" || bad "${s} sequence lines contain * or ."
    if [[ -s "${SPECIES_GFF3}" ]]; then
        m=$(awk -F'\t' 'NR==FNR{if(/^>/){split(substr($0,2),a," ");p[a[1]]=1};next}
                        $3=="mRNA"||$3=="transcript"{if(match($9,/ID=[^;]+/)){i=substr($9,RSTART+3,RLENGTH-3);if(i in p&&!(i in u)){u[i]=1;k++}}}
                        END{print k+0}' "${QUERY_PROTEOME}" "${SPECIES_GFF3}")
        (( m == n )) && ok "all ${n} protein IDs are in the GFF3" || bad "only ${m} of ${n} protein IDs are GFF3 mRNA IDs (expected for NCBI genomes)"
    else bad "GFF3 missing: ${SPECIES_GFF3:-not set}"; fi
    [[ -e "${RUN_DIR}" ]] && bad "run folder already exists: ${RUN_DIR}" || ok "run folder is new: ${RUN_DIR}"
else bad "species '${SPECIES}' could not be configured (is this run_config.sh up to date?)"; fi

echo "== scratch: disk space and file count"
df -h "${BASE}" | sed 's/^/  /'
free_gb=$(( $(df -Pk "${BASE}" | awk 'END{print $4}') / 1048576 ))
(( free_gb >= NEED_GB )) && ok "${free_gb} GB free (want ${NEED_GB})" || bad "${free_gb} GB free (want ${NEED_GB})"
df -Pi "${BASE}" | sed 's/^/  /'
free_f=$(df -Pi "${BASE}" | awk 'END{print $4}')
if [[ "${free_f}" =~ ^[0-9]+$ ]]; then
    (( free_f >= NEED_FILES )) && ok "${free_f} files free (want ${NEED_FILES})" || bad "${free_f} files free (want ${NEED_FILES})"
else bad "could not read the free file count"; fi
echo "  existing runs:"; du -sh "${BASE}"/runs/* 2>/dev/null | sort -h | sed 's/^/    /'

echo "== /nethome (default staging folder is on it)"
df -h "${NETHOME}" | sed 's/^/  /'

echo "== memory and slots (for reading, no pass/fail)"
echo "  Largest requests: InterProScan mem=56000, SignalP and each DeepTMHMM chunk mem=16000; OrthoFinder runs only on gpu1/gpu2"
bqueues bigmem 2>&1 | sed 's/^/  /'
bhosts gpu1 gpu2 2>&1 | sed 's/^/  /'
lsload -w gpu1 gpu2 2>&1 | sed 's/^/  /'
echo "  hosts by free memory (top 12):"
lsload -w -R "select[mem>16000] order[mem]" 2>&1 | head -13 | sed 's/^/    /'
echo "  your jobs:"; bjobs -w 2>&1 | sed 's/^/    /'

echo "== scripts used by the run"
md5sum "${SCRIPT_DIR}/submit_pipeline.sh" "${SCRIPT_DIR}/run_config.sh" "${BASE}/scripts/08_merge_annotate.py" 2>&1 | sed 's/^/  /'

echo "== conda envs, tools, databases (check_envs.sh)"
bash "${SCRIPT_DIR}/check_envs.sh" 2>&1 | grep -E "FAIL|failed" | sed 's/^/  /'

echo
(( fail == 0 )) && echo "Space and input checks passed. Also check the check_envs.sh lines above: they should read '0 item(s) failed.'" \
                || echo "${fail} check(s) failed. Don't submit yet."
