#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
export X38_CHECK=1
for op in boxes verify_boxes panel fit transfer verify_panels; do
    python3 -B experiments/X38/"$op".py
done
