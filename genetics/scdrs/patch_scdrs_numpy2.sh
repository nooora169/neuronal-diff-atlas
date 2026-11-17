#!/bin/bash
# scDRS 1.0.2 with NumPy >= 2: three one-line fixes in scdrs/method.py, all in
# test_gearysc (the heterogeneity test run by perform-downstream / group analysis).
# compute-score is unaffected.
#   rankdata() returns float -> cast the index to int
#   np.float_ (removed in NumPy 2.0) -> np.float64 (twice)
# Usage: bash patch_scdrs_numpy2.sh [python]   (default: python on PATH)
set -euo pipefail
PY=${1:-python}
F=$("$PY" -c "import scdrs.method as m; print(m.__file__)")
[ -f "$F.orig" ] || cp "$F" "$F.orig"
sed -i.bak 's/return np.sort(ref)\[rankdata(v, method="ordinal") - 1\]/return np.sort(ref)[(rankdata(v, method="ordinal") - 1).astype(int)]/' "$F"
sed -i.bak -e 's/np\.float_\([^a-zA-Z0-9_]\)/np.float64\1/g' -e 's/np\.float_$/np.float64/' "$F"
rm -f "$F.bak"
if grep -nE 'np\.float_([^a-zA-Z0-9_]|$)' "$F"; then echo "np.float_ still present" >&2; exit 1; fi
grep -q 'astype(int)\]' "$F" || { echo "rankdata patch not applied" >&2; exit 1; }
find "$(dirname "$F")" -name __pycache__ -prune -exec rm -rf {} +
diff "$F.orig" "$F" || true
