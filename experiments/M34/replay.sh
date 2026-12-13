#!/bin/sh
set -eu
d=experiments/M34
tmp=$(mktemp -d)
py=${PYTHON:-python3}
"$py" "$d/build.py" "$tmp"
"$py" "$d/returning.py" ask "$tmp"
"$py" "$d/target.py" "$tmp"
for file in actors.bin sound.bin answer.bin delay.json target.json; do
    cmp "$tmp/$file" "$d/$file"
done
mkdir "$tmp/listener"
cp "$tmp/sound.bin" "$tmp/answer.bin" "$tmp/listener/"
"$py" "$d/returning.py" receive "$tmp/listener"
cmp "$tmp/listener/copy-actors.bin" "$d/actors.bin"
for file in carrier.bin deck.bin blind.bin; do
    cmp "$tmp/listener/copy-$file" "experiments/M33/$file"
done
