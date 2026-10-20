#!/usr/bin/env bash
set -euo pipefail

EXAMPLE_FILES=$(find ../../examples -type f -name "*.cpp")
for EXAMPLE in $EXAMPLE_FILES; do
  echo "Generating Table for:"
  echo $EXAMPLE
  ./generateTable.py $EXAMPLE
done

echo "Finished"