#!/bin/bash
# Pipeline stage 2: qFit on the composite omit map.
# Usage: qfit.sh CONFIG ID NPROC   (run inside the structure directory)
# Output: multiconformer_model2.pdb (qFit's output, unchanged; input to the
#         final refinement)

set -uo pipefail
CONFIG="$1"; ID="$2"; NPROC="$3"
# shellcheck source=/dev/null
source "${CONFIG}"
source "$(dirname "$0")/common.sh"
id=$(echo "${ID}" | tr '[:upper:]' '[:lower:]')

refined="${id}.updated_refine_001.pdb"
require_files composite_omit_map.mtz "${refined}"
rm -f multiconformer_model2.pdb

# --scale-rmask is always passed, so the log records the value used.
run qfit_protein composite_omit_map.mtz -l 2FOFCWT,PH2FOFCWT "${refined}" -p "${NPROC}" \
  --scale-rmask "${QFIT_SCALE_RMASK:-1.0}"
require_files multiconformer_model2.pdb
