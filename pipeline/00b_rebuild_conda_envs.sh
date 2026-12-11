#!/usr/bin/env bash
# ============================================================
# 00b_rebuild_conda_envs.sh — rebuild ONLY the conda environments
# (databases, InterProScan and DeepTMHMM install dirs are left untouched).
#
# Run on a Pegasus login node, after `bash pipeline/check_envs.sh`:
#   bash pipeline/00b_rebuild_conda_envs.sh annotation  ~/signalp6_slow_sequential/signalp-6-package
#   (SignalP 6 source: an unpacked signalp-6-package/ folder OR the DTU license tarball)
#   bash pipeline/00b_rebuild_conda_envs.sh orthofinder
#
# Version pins come from the "Known Issues and Fixes" table in pipeline/README.md:
#   numpy<2.0, fair-esm==0.4.0 (SignalP 6 / DeepTMHMM); openjdk 17 for InterProScan 5.78-109.0
#   (as in 00_setup_annotation_env.sh; an unpinned solve picks the newest Java).
# ============================================================
set -euo pipefail
export PS1="${PS1:-}"   # conda.sh reads PS1; unset in batch jobs breaks `set -u`
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/run_config.sh" ""   # "" so this script's args are not read as a species
source "${NETHOME}/anaconda3/etc/profile.d/conda.sh"

TARGET="${1:-}"

# Use micromamba (fast solver) for env creation when available; envs go to ~/micromamba/envs,
# which anaconda also searches (conda config --append envs_dirs ~/micromamba/envs), so
# `conda activate <env>` in the pipeline keeps working unchanged.
# Envs, package cache and pip cache all live on scratch: /nethome has a per-user quota
# (torch alone is ~2-3 GB). /scratch/dark_genes/envs is already in conda's envs_dirs,
# so `conda activate annotation_env` finds it by name.
ENV_DIR="/scratch/dark_genes/envs"
export CONDA_PKGS_DIRS="/scratch/dark_genes/conda_pkgs"
export PIP_CACHE_DIR="/scratch/dark_genes/pip_cache"
mkdir -p "${ENV_DIR}" "${CONDA_PKGS_DIRS}" "${PIP_CACHE_DIR}"
if [[ -x "${NETHOME}/bin/micromamba" ]]; then
    export MAMBA_ROOT_PREFIX="/scratch/dark_genes/micromamba"
    CREATE="${NETHOME}/bin/micromamba create -y -r ${MAMBA_ROOT_PREFIX}"
else
    CREATE="conda create -y"
fi
echo "Env creation via: ${CREATE%% *}  ->  ${ENV_DIR}"
SIGNALP_TARBALL="${2:-}"

# Returns 0 if the env must be created, 1 if it already exists and should be reused.
# Set REBUILD=1 to delete and recreate an existing env.
need_create() {
    local path="${ENV_DIR}/$1"
    if [[ -d "${path}/conda-meta" ]]; then
        if [[ "${REBUILD:-0}" == "1" ]]; then
            echo "REBUILD=1: removing existing ${path}"; rm -rf "${path}"; return 0
        fi
        echo "Env exists at ${path}: skipping creation (set REBUILD=1 to recreate)"; return 1
    fi
    return 0
}

case "${TARGET}" in
annotation)
    [[ -e "${SIGNALP_TARBALL}" ]] || { echo "ERROR: give the SignalP 6 package folder or license tarball as arg 2"; exit 1; }
    if need_create annotation_env; then
    ${CREATE} -p "${ENV_DIR}/annotation_env" --override-channels -c conda-forge -c bioconda \
        python=3.11 eggnog-mapper diamond hmmer blast "openjdk=17" "numpy<2.0"
    fi
    set +u; conda activate "${ENV_DIR}/annotation_env"; set -u   # activate.d scripts (e.g. openjdk) may read unset vars

    # CPU-only torch: SignalP 6 and DeepTMHMM run as CPU jobs here. The default PyPI torch
    # pulls the CUDA stack (several GB, tens of thousands of files) and /scratch has a ~1M file quota.
    pip install --quiet torch --index-url https://download.pytorch.org/whl/cpu
    pip install --quiet "numpy<2.0" pandas biopython openpyxl tqdm h5py \
        PeptideBuilder matplotlib "fair-esm==0.4.0"

    # SignalP 6 (DTU academic license): install package, then copy model weights in
    tmp=""
    if [[ -d "${SIGNALP_TARBALL}" ]]; then
        pkg="${SIGNALP_TARBALL}"
    else
        tmp=$(mktemp -d)
        tar -xzf "${SIGNALP_TARBALL}" -C "${tmp}"
        pkg=$(find "${tmp}" -maxdepth 2 -type d -name "signalp-6-package" | head -1)
    fi
    [[ -d "${pkg}/models" ]] || { echo "ERROR: no models/ folder in ${pkg}"; exit 1; }
    pip install --quiet "${pkg}"
    sp_dir=$(python -c "import signalp, os; print(os.path.dirname(signalp.__file__))")
    mkdir -p "${sp_dir}/model_weights"
    cp -r "${pkg}"/models/. "${sp_dir}/model_weights/"   # copies .pt files and any sub-folders (slow-sequential models)
    [[ -n "${tmp}" ]] && rm -rf "${tmp}"

    # Activation hook: eggNOG data dir + conda libs (see README "Conda Environments")
    mkdir -p "${CONDA_PREFIX}/etc/conda/activate.d"
    cat > "${CONDA_PREFIX}/etc/conda/activate.d/eggnog.sh" <<HOOK
export EGGNOG_DATA_DIR="${EGGNOG_DATA_DIR}"
export LD_LIBRARY_PATH="\${CONDA_PREFIX}/lib:\${LD_LIBRARY_PATH:-}"
HOOK
    set +u; conda deactivate; set -u
    ;;
orthofinder)
    need_create orthofinder_env || exit 0
    # OrthoFinder 3.1.0 was used for the earlier species runs; drop the pin if the solver cannot find it
    ${CREATE} -p "${ENV_DIR}/orthofinder_env" --override-channels -c conda-forge -c bioconda \
        "orthofinder=3.1.0" mafft fasttree
    ;;
*)
    echo "Usage: bash $0 annotation <signalp-6-package folder or tarball> | orthofinder"; exit 1 ;;
esac

echo "Done. Re-run: bash ${SCRIPT_DIR}/check_envs.sh"
