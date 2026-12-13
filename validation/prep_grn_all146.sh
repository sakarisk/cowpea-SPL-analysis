#!/bin/bash
# Prepare (NOT launch) a GRNBoost2 sensitivity run on all 146 runs. Backs up the current config first.
# Usage: bash prep_grn_all146.sh /path/to/cowpea_SPL_requant_pipeline
set -euo pipefail
PROJ="${1:?give project dir}"; cd "$PROJ"
CFG=grn_run/grn_config.sh
[ -f "$CFG" ] || { echo "missing $CFG"; exit 1; }
STAMP=$(date +%Y%m%d_%H%M%S)
cp -p "$CFG" "grn_run/grn_config.sh.bak_$STAMP"
echo "backup: grn_run/grn_config.sh.bak_$STAMP"
echo "--- current config ---"; cat "$CFG"
echo "--- launch scripts (for confirming the pattern) ---"
ls grn_run/
for f in grn_run/submit_grn.sh grn_run/grnboost2.sbatch; do [ -f "$f" ] && { echo "=== $f ==="; cat "$f"; }; done
# Write the alternative config next to the original (does not replace it)
sed -e 's#^GRN_EXCLUDE=.*#GRN_EXCLUDE="SRR5648397"#' -e "s#^GRN_WORK=.*#GRN_WORK=$PROJ/grn_results_salmon_all146#" "$CFG" > grn_run/grn_config_all146.sh
echo "--- proposed config (diff vs current) ---"; diff "$CFG" grn_run/grn_config_all146.sh || true
echo "Nothing launched. Paste this output back; I will give the exact submit line."
