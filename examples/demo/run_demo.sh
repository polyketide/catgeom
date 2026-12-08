#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
catgeom --ref examples/hkas/8X3X.cif.gz --pred examples/hkas/8X3X.cif.gz \
  --lig ENO --nac "TPP:C2,ENO:C2" --attack "A/TPP:C2,A/ENO:C2" --json > examples/demo/8X3X_eval_output.json
catgeom --ref examples/hkas/8X3X.cif.gz --pred examples/hkas/8X3X.cif.gz \
  --lig ENO --nac "TPP:C2,ENO:C2" --attack "A/TPP:C2,A/ENO:C2" > examples/demo/8X3X_eval_summary.txt
