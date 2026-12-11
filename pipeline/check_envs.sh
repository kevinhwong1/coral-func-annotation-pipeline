#!/usr/bin/env bash
# ============================================================
# check_envs.sh — read-only health check of conda envs, tools and databases.
# Run on a Pegasus login node:   bash pipeline/check_envs.sh
# Prints PASS/FAIL per item so you rebuild only what is broken.
# ============================================================
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/run_config.sh" ""       # "" = variables only, never auto-configure a species
source "${NETHOME}/anaconda3/etc/profile.d/conda.sh"

FAILS=0
check() {  # check "label" command...
    local label="$1"; shift
    local out
    if out=$("$@" 2>&1); then
        printf "  PASS  %-28s %s\n" "$label" "$(echo "$out" | grep -m1 -v '^\s*$' | cut -c1-70)"
    else
        printf "  FAIL  %-28s %s\n" "$label" "$(echo "$out" | tail -1 | cut -c1-90)"
        FAILS=$((FAILS + 1))
    fi
}
check_path() { [[ -s "$2" ]] && printf "  PASS  %-28s %s\n" "$1" "$2" || { printf "  FAIL  %-28s missing: %s\n" "$1" "$2"; FAILS=$((FAILS + 1)); }; }

echo "== conda envs =="
conda env list | grep -E "annotation_env|orthofinder_env" || echo "  (neither env listed)"

echo "== annotation_env =="
if conda activate annotation_env 2>/dev/null; then
    export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"
    check "python"              python --version
    check "emapper.py"          emapper.py --version
    check "diamond"             diamond version
    check "hmmsearch"           bash -c "hmmsearch -h | sed -n 2p"
    check "blastp"              blastp -version
    check "java (IPS needs 11+)" bash -c "java -version 2>&1 | head -1"
    check "signalp6"            bash -c "signalp6 --help >/dev/null && echo ok"
    check "python packages"     python -c "import numpy, pandas, Bio, h5py, matplotlib, PeptideBuilder, esm, torch; assert int(numpy.__version__.split('.')[0]) < 2, 'numpy>=2 breaks SignalP/fair-esm'; print('numpy', numpy.__version__, '| torch', torch.__version__, '| biopython', Bio.__version__)"
    check "fair-esm == 0.4.0"   python -c "import importlib.metadata as m; v=m.version('fair-esm'); assert v=='0.4.0', v; print(v)"
    check "signalp model weights" bash -c "find \$(python -c 'import signalp,os;print(os.path.dirname(signalp.__file__))')/model_weights -name '*.pt' | head -1 | grep ."
    check "EGGNOG_DATA_DIR hook" bash -c "[[ -n \"\${EGGNOG_DATA_DIR:-}\" ]] && echo \$EGGNOG_DATA_DIR"
    conda deactivate
else
    echo "  FAIL  annotation_env cannot be activated"; FAILS=$((FAILS + 1))
fi

echo "== orthofinder_env =="
if conda activate orthofinder_env 2>/dev/null; then
    check "orthofinder"         orthofinder -v
    check "mafft"               bash -c "mafft --version 2>&1"
    check "FastTree"            bash -c "FastTree 2>&1 | head -1"
    conda deactivate
else
    echo "  FAIL  orthofinder_env cannot be activated"; FAILS=$((FAILS + 1))
fi

echo "== tools outside conda =="
check_path "InterProScan"          "${INTERPROSCAN_BIN}"
check_path "DeepTMHMM predict.py"  "${DEEPTMHMM_PREDICT}"

echo "== databases =="
check_path "SwissProt FASTA"       "${SWISSPROT_FASTA}"
check_path "SwissProt BLAST db"    "${SWISSPROT_FASTA}.pin"
check_path "Human SwissProt"       "${HUMAN_FASTA}"
check_path "Mouse SwissProt"       "${MOUSE_FASTA}"
check_path "eggNOG db"             "${EGGNOG_DB}/eggnog.db"
check_path "eggNOG diamond db"     "${EGGNOG_DB}/eggnog_proteins.dmnd"
check_path "AnimalTFDB HMM"        "${ANIMALTFDB_HMM}"
check_path "Tier 3 HMM"            "${TIER3_HMM}"
check_path "Tier 4 FASTA"          "${TIER4_FASTA}"
check_path "Nvec proteome"         "${NVEC_PROTEOME}"

echo "== Past inputs =="
check_path "Past proteome"  "${NETHOME}/genomes/Past_v2/Porites_astreoides_v2_proteins_gffread_longest.fa"
check_path "Past GFF3"      "${NETHOME}/genomes/Past_v2/Porites_astreoides_v2.gff3"

echo ""
echo "${FAILS} item(s) failed."
