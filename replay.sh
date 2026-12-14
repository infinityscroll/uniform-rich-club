#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
py=${PYTHON:-python3}
"$py" verify.py
# Work on a temporary copy to keep the reference files unchanged.
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp *.py *.cpp *.sh *.json *.jsonl tasks.txt "$tmp/"
mkdir -p "$tmp/work" "$tmp/expected/work"
cp *.json *.jsonl tasks.txt "$tmp/expected/"
cp work/census.txt "$tmp/work/"
cp work/census.txt "$tmp/expected/work/"
for f in work/IMDB-*.zip; do if test -f "$f"; then cp "$f" "$tmp/work/"; fi; done
cd "$tmp"
sh build.sh
"$py" checks.py
"$py" validate.py
"$py" test_endpoint.py
"$py" challenge.py
if test "${1:-}" = full; then
    "$py" field.py
    "$py" verify.py inputs.jsonl tasks.txt scans.jsonl
fi
if test "${1:-}" = full || test "${1:-}" = exact; then
    ./census < tasks.txt > work/census.txt
    "$py" verify.py work/census.txt
fi
"$py" analyze.py --final
"$py" verify.py summary.json comparisons.jsonl checks.json validation.json challenge.json
if test "${1:-}" = full; then
    "$py" deployment.py
    "$py" targets.py
    "$py" trial.py
    "$py" accuracy.py
    "$py" repeat.py
    "$py" verify.py deployment.json targets.json trial.json trial.jsonl accuracy.json accuracy.jsonl repeat.json
fi
echo 'Replay passed'
