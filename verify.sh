#!/bin/sh
# Needs GAP 4 (standard installation) and Python 3.8+. Takes about a minute.
cd "$(dirname "$0")" || exit 1
gap -q verify.g </dev/null | tee gap-output.txt
python3 g5_without_gap.py | tee python-output.txt
grep -q "ALL CHECKS PASSED" gap-output.txt && grep -q "degree sum 192 .*table sum 184" python-output.txt && echo "RESULT: verified" || { echo "RESULT: FAILED"; exit 1; }
