#!/usr/bin/env bash
# Regenerate every reference output in Examples/ and compare it with the
# stored file. Each .out and .einsum file starts with a comment header whose
# "Command:" line gives the command; the header and "Time =" lines are ignored.
#
# Usage (from the repository root, after building Main.exe):
#   bash Examples/check_outputs.sh

set -u
cd "$(dirname "$0")/.." || exit 1

if [ ! -x ./Main.exe ]; then
    echo "Main.exe not found; build it first (make -f Makefiles/makefile_GNU)." >&2
    exit 1
fi

# Drop the leading header comment block and the run-time line.
strip() { awk 'h == 0 && /^[%#] / { next } { h = 1 } !/^Time = /' "$1"; }

status=0
check() {  # check <reference file> <command...>
    local ref=$1; shift
    if diff -q <("$@" | grep -v '^Time = ') <(strip "$ref") > /dev/null; then
        echo "OK    $ref"
    else
        echo "DIFF  $ref"
        status=1
    fi
}

for ref in Examples/*.out Examples/*.einsum; do
    cmd=$(sed -n 's/^[%#] Command: //p' "$ref" | head -n 1)
    if [ -z "$cmd" ]; then
        echo "SKIP  $ref (no Command: header)"
        continue
    fi
    # shellcheck disable=SC2086
    check "$ref" $cmd
done

# AMC output has no header line, so its command is listed here.
check Examples/Eom_Ccsd.amc ./Main.exe Examples/Eom_Ccsd.in --format=amc

exit $status
