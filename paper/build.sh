#!/usr/bin/env bash
# Build paper.pdf with the JOSS toolchain (openjournals/inara in docker) and run the
# checks the editorial bot runs on submission: word count and required section headings.
#
#   ./build.sh            build pdf (-p: without the DRAFT watermark)
#   ./build.sh --open     build and open the pdf
#   ./build.sh --pull     refresh the inara image first
set -euo pipefail
cd "$(dirname "$0")"

IMAGE=openjournals/inara
OPEN=0
for arg in "$@"; do
    case "$arg" in
        --open) OPEN=1 ;;
        --pull) docker pull "$IMAGE" ;;
        *) echo "unknown argument: $arg" >&2; exit 2 ;;
    esac
done

if ! docker image inspect "$IMAGE" >/dev/null 2>&1; then
    echo "pulling $IMAGE (first run only)"
    docker pull "$IMAGE"
fi

docker run --rm \
    --volume "$PWD":/data \
    --user "$(id -u):$(id -g)" \
    --env JOURNAL=joss \
    "$IMAGE" -o pdf -p paper.md

echo
echo "== bot checks =="
words=$(wc -w < paper.md)
flag="ok"
[ "$words" -gt 1800 ] && flag="WARN (>1800)"
[ "$words" -gt 1999 ] && flag="FAIL (>1999)"
echo "word count (raw wc -w, header and comments included): $words  $flag"
for h in "Statement of need" "State of the field" "Software design" "Research impact" "AI usage disclosure"; do
    if grep -qiE "^# $h" paper.md; then
        echo "section found: $h"
    else
        echo "SECTION MISSING: $h"
    fi
done
echo
echo "output: $PWD/paper.pdf"

if [ "$OPEN" = 1 ]; then
    xdg-open paper.pdf >/dev/null 2>&1 || open paper.pdf || true
fi
