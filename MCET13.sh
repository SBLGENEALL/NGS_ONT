#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
if [[ "$(id -un)" != MCET13 ]]; then
    echo "Sign in as MCET13 to use this launcher." >&2
    exit 1
fi
PROJECT_DIR="$PWD"
export ONT_UI_ADDRESS=127.0.0.1
export ONT_UI_PORT=8513
export ONT_SERVER_ROOT=/data
export ONT_SERVER_START=/data
export ONT_SAMPLE_ROOT=/var/lib/minknow/data
if [[ -z "${ONT_CONDA_ENV:-}" && -r "$HOME/.config/ont-analyzer/env-path" ]]; then
    export ONT_CONDA_ENV="$(cat "$HOME/.config/ont-analyzer/env-path")"
fi
export ONT_LOG_ROOT="$PWD/usage_logs"
export ONT_UI_RUN_ROOT="$PWD/ui_runs"
if [[ -z "${ONT_CONDA_ENV:-}" ]]; then
    for env_dir in "$HOME/conda_envs/NGS_ONT_env" "$HOME/conda_envs/NGS_env" "$HOME/miniconda3/envs/NGS_ONT_env" "$HOME/anaconda3/envs/NGS_ONT_env"; do
        if [[ -x "$env_dir/bin/streamlit" ]]; then
            export ONT_CONDA_ENV="$env_dir"
            break
        fi
    done
fi
CONDA_BASE="${CONDA_BASE:-/home/mcet/anaconda3}"
CONDA_ENV="${ONT_CONDA_ENV:-$HOME/conda_envs/NGS_ONT_env}"
UI_ADDRESS="${ONT_UI_ADDRESS:-127.0.0.1}"
UI_PORT="$ONT_UI_PORT"
SERVER_ROOT="${ONT_SERVER_ROOT:-/data}"
SERVER_START="${ONT_SERVER_START:-$SERVER_ROOT}"
LOG_ROOT="${ONT_LOG_ROOT:-$PROJECT_DIR/usage_logs}"
UI_RUN_ROOT="${ONT_UI_RUN_ROOT:-$PROJECT_DIR/ui_runs}"
LAUNCH_USER="$(printf '%s' "${*:-unknown}" | tr -cd '[:alnum:]_.@ -')"
LAUNCHED_AT="$(TZ=Asia/Seoul date '+%Y-%m-%dT%H:%M:%S%z')"

if [[ ! -d "$PROJECT_DIR" ]]; then
    echo "ONT project folder was not found: $PROJECT_DIR" >&2
    exit 1
fi
if [[ ! -x "$CONDA_ENV/bin/streamlit" ]]; then
    echo "NGS_ONT_env does not contain Streamlit: $CONDA_ENV" >&2
    exit 1
fi

if [[ -f "$CONDA_BASE/etc/profile.d/conda.sh" ]]; then
    # Conda activation hooks may read unset variables (e.g. PS1).
    set +u
    # shellcheck disable=SC1091
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV"
    set -u
else
    export PATH="$CONDA_ENV/bin:$PATH"
    export CONDA_PREFIX="$CONDA_ENV"
fi

cd "$PROJECT_DIR"
{
    echo "Project: $PWD"
    echo "Environment: $CONDA_ENV"
    "$CONDA_ENV/bin/python" -B - <<'PY'
from pathlib import Path
from ont_ui import batch
print("Batch module:", batch.__file__)
print("Reference formats:", batch.REFERENCE_SUFFIXES)
if Path(batch.__file__).resolve() != Path("ont_ui/batch.py").resolve():
    raise SystemExit("Unexpected batch module path")
if ".dna" not in batch.REFERENCE_SUFFIXES or not hasattr(batch, "_snapgene_reference"):
    raise SystemExit("Update ont_ui/batch.py")
if "SnapGene (.dna)" not in Path("app.py").read_text(encoding="utf-8"):
    raise SystemExit("Update app.py")
print("SnapGene support on disk: OK (no restart)")
PY
    for tool in minimap2 samtools; do
        command -v "$tool" >/dev/null || { echo "Missing: $tool" >&2; exit 1; }
    done
    for dir in "$SERVER_ROOT" "$ONT_SAMPLE_ROOT"; do
        [[ -r "$dir" && -x "$dir" ]] || echo "Check access to: $dir" >&2
    done
}
if [[ "${1:-}" == "--check" ]]; then exit 0; fi
if timeout 1 bash -c '</dev/tcp/127.0.0.1/8513' 2>/dev/null; then
    pid="$(cat .ont_ui.pid 2>/dev/null || true)"
    if [[ ! "$pid" =~ ^[1-9][0-9]*$ ]] || ! grep -aFq "$PWD/app.py" "/proc/$pid/cmdline" 2>/dev/null; then
        echo "Port 8513 is already in use. Check the existing service." >&2
        exit 1
    fi
    echo "Reusing MCET13 UI. No process was restarted."
    exit 0
fi
chmod u+x run_ui.sh run_pipeline.sh
mkdir -p "$LOG_ROOT" "$UI_RUN_ROOT"
printf '%s\tUI_LAUNCH\t%s\n' "$LAUNCHED_AT" "${LAUNCH_USER:-unknown}" \
    >> "$LOG_ROOT/ui_access.log"

ONT_CONDA_ENV="$CONDA_ENV" \
ONT_UI_ADDRESS="$UI_ADDRESS" \
ONT_UI_PORT="$UI_PORT" \
ONT_SERVER_ROOT="$SERVER_ROOT" \
ONT_SERVER_START="$SERVER_START" \
ONT_LOG_ROOT="$LOG_ROOT" \
ONT_UI_RUN_ROOT="$UI_RUN_ROOT" \
bash ./launch_ui.sh --background

echo "ONT Plasmid Analyzer launch requested on 127.0.0.1:8513."
