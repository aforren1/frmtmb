#!/bin/bash
# Lane dcond: run the Rd-example harvest after the test harvest ends, so
# that the lane holds one harvest R process at a time.
cd "$(dirname "$0")/.."
while kill -0 "$1" 2>/dev/null; do sleep 20; done
echo "test driver $1 ended $(date +%T)"
bash dev/dcond-harvest-rd.sh dev/dcond-out/list-rd.txt rd
