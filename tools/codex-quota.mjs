#!/usr/bin/env node
// tools/codex-quota.mjs [--reset]
// Reads the Codex account's rate limits through `codex app-server` (stdio JSON-RPC).
// With --reset, redeems one rate-limit reset credit, but only if a limit is actually reached
// (ordinary usage not allowed, or a window at >= 100%). Prints one JSON line.
import { spawn } from 'node:child_process';
import { randomUUID } from 'node:crypto';

const wantReset = process.argv.includes('--reset');
const child = spawn('codex', ['app-server'], { stdio: ['pipe', 'pipe', 'ignore'] });
let buf = '', serial = 0;
const pending = new Map();
child.stdout.setEncoding('utf8');
child.stdout.on('data', (chunk) => {
  buf += chunk;
  for (let i; (i = buf.indexOf('\n')) !== -1;) {
    const line = buf.slice(0, i).trim();
    buf = buf.slice(i + 1);
    if (!line) continue;
    let msg; try { msg = JSON.parse(line); } catch { continue; }
    if (msg.id != null && pending.has(msg.id)) {
      const { resolve, reject } = pending.get(msg.id);
      pending.delete(msg.id);
      msg.error ? reject(new Error(JSON.stringify(msg.error))) : resolve(msg.result);
    }
  }
});
const call = (method, params) => new Promise((resolve, reject) => {
  const id = ++serial;
  pending.set(id, { resolve, reject });
  child.stdin.write(JSON.stringify({ jsonrpc: '2.0', id, method, params }) + '\n');
});
const timer = setTimeout(() => { console.log(JSON.stringify({ error: 'timeout' })); child.kill(); process.exit(2); }, 60000);

try {
  await call('initialize', { clientInfo: { name: 'deck-tools', title: 'deck-tools', version: '1.0.0' } });
  child.stdin.write(JSON.stringify({ jsonrpc: '2.0', method: 'initialized' }) + '\n');
  const r = await call('account/rateLimits/read', {});
  const snaps = [r.rateLimits, ...Object.values(r.rateLimitsByLimitId || {})].filter(Boolean);
  const windows = [];
  for (const s of snaps) for (const k of ['primary', 'secondary']) if (s[k])
    windows.push({ limit: s.limitName || s.limitId || 'default', window: k, used: s[k].usedPercent,
      mins: s[k].windowDurationMins, resetsAt: s[k].resetsAt ? new Date(s[k].resetsAt * 1000).toISOString() : null });
  const credits = r.rateLimitResetCredits ?? null;
  const reached = r.ordinaryUsageAllowed === false || windows.some((w) => w.used >= 100);
  const out = { ordinaryUsageAllowed: r.ordinaryUsageAllowed ?? null, reached, windows, resetCredits: credits };
  if (wantReset) {
    if (!reached) out.reset = 'skipped: no limit reached';
    else out.reset = (await call('account/rateLimitResetCredit/consume', { idempotencyKey: randomUUID() })).outcome;
  }
  console.log(JSON.stringify(out));
} catch (e) {
  console.log(JSON.stringify({ error: String(e.message || e) }));
} finally {
  clearTimeout(timer);
  child.kill();
}
