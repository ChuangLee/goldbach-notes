#!/usr/bin/env bash
# tools/run-limited.sh [-m GB] <command...>
# Runs a local experiment under a hard address-space cap (default 3 GB) and low priority, so a runaway
# job fails with MemoryError instead of exhausting the 7 GB machine (2026-12-11: a 6.4 GB python job
# OOM-killed the whole tmux service). All local numeric experiments must go through this wrapper.
gb=3
if [ "${1:-}" = "-m" ]; then gb=$2; shift 2; fi
[ "$gb" -gt 4 ] && { echo "run-limited: cap above 4 GB refused" >&2; exit 2; }
exec nice -n 10 prlimit --as=$((gb*1024*1024*1024)) -- "$@"
