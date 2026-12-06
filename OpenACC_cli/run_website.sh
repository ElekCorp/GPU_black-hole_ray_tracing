#!/bin/bash
# Starts the click-to-zoom web UI. Build first with `make` (inside the nvcc distrobox); main then
# runs on the host too, since make copies the NVHPC runtime it needs to lib/.
set -e
cd "$(dirname "$(readlink -f "$0")")"

if [ ! -x ./main ]; then
    echo "./main is missing: run make first" >&2
    exit 1
fi

# Python deps come from this directory's pixi environment when pixi is installed.
if command -v pixi >/dev/null 2>&1; then
    exec pixi run streamlit run cli_wrapper_server.py "$@"
fi
exec streamlit run cli_wrapper_server.py "$@"
