"""Count completed B rounds in bus order, starting with the M28–M34 review."""
import json
from pathlib import Path
import re


def window(records):
    seen, pending = set(), []
    for seq, host, kind, ref, body in records:
        if host != "B" or kind != "res":
            continue
        if ref == "review/B":
            rounds = body[1]["rounds"]
            if len(rounds) != 7 or rounds != pending[:7]:
                raise ValueError(f"bus {seq}: expected review of {pending[:7]}")
            del pending[:7]
            continue
        match = re.fullmatch(r"(?:experiments/)?M(\d+)", ref)
        if match:
            number = int(match[1])
            if number >= 28 and number not in seen:
                seen.add(number)
                pending.append(f"M{number}")
    return {"due": len(pending) >= 7, "rounds": pending[:7],
            "remaining": max(0, 7-len(pending)), "queued": pending[7:]}


if __name__ == "__main__":
    bus = Path(__file__).resolve().parents[1] / "x/bus.jsonl"
    with bus.open(encoding="utf-8") as stream:
        print(json.dumps(window(json.loads(line) for line in stream if line.strip())))
