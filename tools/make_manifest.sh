#!/usr/bin/env bash
# make_manifest.sh — regenerate the evidence manifest for the paper package.
#
# The R0 manifest hashed 35 result files and recorded a limitation: the old MAT
# files carry no source hash, so a stored number can be verified but the exact
# code that produced it cannot.  Every manifest from here on therefore hashes
# BOTH the results and the sources that produced them, in one file.
#
#   bash tools/make_manifest.sh [outfile]
#
# Default outfile: results/evidence_manifest.json
set -u

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${1:-$ROOT/results/evidence_manifest.json}"
cd "$ROOT" || exit 1

emit_group () {          # $1 = json key, rest = find args
  local key="$1"; shift
  printf '  "%s": [\n' "$key"
  local first=1
  while IFS= read -r f; do
    [ -f "$f" ] || continue
    local h sz
    h=$(sha256sum "$f" | cut -d' ' -f1)
    sz=$(wc -c < "$f" | tr -d ' ')
    [ $first -eq 0 ] && printf ',\n'
    printf '    {"path": "%s", "sha256": "%s", "bytes": %s}' "${f#./}" "$h" "$sz"
    first=0
  done < <(find "$@" -type f 2>/dev/null | sort)
  printf '\n  ]'
}

{
  printf '{\n'
  printf '  "generated": "%s",\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf '  "version": "%s",\n' "$(cat VERSION 2>/dev/null | tr -d '\r\n')"
  printf '  "note": "results 与 src 一并记录哈希：只有结果哈希无法证明产生它的代码版本",\n'
  emit_group "results" ./results -name '*.mat' -o -path './results/*' -name '*.json'
  printf ',\n'
  emit_group "sources" ./src -name '*.m'
  printf ',\n'
  emit_group "docs"    ./docs -name '*.md' -o -path './docs/*' -name '*.html'
  printf ',\n'
  emit_group "toplevel" . -maxdepth 1 -name 'CHANGELOG.md' -o -maxdepth 1 -name 'README.md' -o -maxdepth 1 -name 'VERSION' -o -maxdepth 1 -name 'init_project.m'
  printf '\n}\n'
} > "$OUT"

n=$(grep -c '"sha256"' "$OUT")
echo "manifest -> $OUT   ($n 个文件)"
