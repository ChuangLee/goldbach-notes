#!/usr/bin/env bash
# tools/dispatch.sh <name> <prompt-file> [effort]
# Runs one Codex agent (gpt-6.2-astra, reasoning effort default "max") on this project.
# Log: logs/<name>.log ; final message: logs/<name>.md.
# On a Codex usage limit, redeems one reset credit (tools/codex-quota.mjs --reset; user authorised
# auto-reset for the Goldbach project on 2026-12-08) and re-runs with a "continue" preamble; at most 2 retries.
set -u
cd "$(dirname "$0")/.."
name=$1; prompt=$2; effort=${3:-max}; tries=0
run(){ codex exec --skip-git-repo-check -m gpt-6.2-astra -c model_reasoning_effort="\"$effort\"" -c project_doc_max_bytes=131072 -C "$PWD" -o "logs/$name.md" - < "$1" >> "logs/$name.log" 2>&1; }
: > "logs/$name.log"
run "$prompt"
while grep -qiE 'usage limit|rate limit reached|You.ve hit your' "logs/$name.log" && [ ! -s "logs/$name.md" ] && [ $tries -lt 2 ]; do
  tries=$((tries+1))
  echo "== $(date +%H:%M) quota hit, redeeming a reset credit" >> "logs/$name.log"
  if [ -e tools/NO_RESET ]; then echo "== reset credit use is disabled (tools/NO_RESET present; user instruction 2026-12-11); stopping" >> "logs/$name.log"; break; fi
  node tools/codex-quota.mjs --reset >> "logs/$name.log" 2>&1
  { printf 'You were interrupted by a usage limit. The files on disk hold your work so far: inspect them first, then continue the same task from where it stopped.\n\n'; cat "$prompt"; } > "logs/$name.retry.prompt.md"
  run "logs/$name.retry.prompt.md"
done
echo "== $(date +%H:%M) dispatch finished: $name (report $(wc -c < "logs/$name.md" 2>/dev/null || echo 0) bytes)" >> "logs/$name.log"
