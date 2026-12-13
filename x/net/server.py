"""goldbach hub: 多机实时总线。stdlib only。
RUN: HUB_DB=/var/lib/goldbach-hub/hub.db HUB_TOKENS=/etc/goldbach-hub/tokens.json python3 x/net/server.py [port]
鉴权: X-Hub-Host, X-Hub-Ts, X-Hub-Sig = hex(HMAC_SHA256(token[host], METHOD\\nPATH?QUERY\\nTS\\nsha256(body)))，|now-ts|<=300。
API (JSON):
  GET  /health                               无鉴权
  POST /msg   {to,kind,ref,body}             -> {seq}           kind 同 x/spec.json（claim res ask ack job il ...）
  GET  /msg?after=<seq>&wait=<0..50>&to=<h>  -> {msgs:[[seq,ts,from,to,kind,ref,body]],last}   长轮询
  POST /seq   {name}                         -> {name,n}        原子计数器（bus 序号、M 编号、R 编号）
  POST /job   {exe,in,out,mem_gb,why}        -> {id}
  GET  /job?state=open|leased|done           -> {jobs:[...]}
  POST /job/claim {id,ttl}                   -> {ok,lease_until}
  POST /job/done  {id,res}                   -> {ok}
  POST /beat  {state}                        -> {peers:{host:[ts,state]}}
  POST /lock  {name,ttl}  /  POST /unlock {name}   -> {ok,holder}   咨询锁
"""
import hashlib, hmac, json, os, sqlite3, sys, threading, time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlsplit, parse_qs
DB = os.environ.get("HUB_DB", "hub.db"); TOK = os.environ.get("HUB_TOKENS", "tokens.json"); MAXB = 1 << 20
cv = threading.Condition()
def db():
    c = sqlite3.connect(DB, timeout=30); c.execute("pragma journal_mode=wal"); return c
def init():
    c = db()
    c.executescript("""create table if not exists msg(seq integer primary key autoincrement,ts real,src text,dst text,kind text,ref text,body text);
    create table if not exists ctr(name text primary key,n integer);
    create table if not exists job(id integer primary key autoincrement,ts real,src text,spec text,state text,holder text,lease real,res text);
    create table if not exists beat(host text primary key,ts real,state text);
    create table if not exists lock(name text primary key,holder text,until real);""")
    c.commit(); c.close()
def tokens():
    return json.load(open(TOK))
class H(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    def log_message(self, *a): pass
    def out(self, code, obj):
        b = json.dumps(obj, ensure_ascii=False, separators=(",", ":")).encode()
        self.send_response(code); self.send_header("Content-Type", "application/json"); self.send_header("Content-Length", str(len(b))); self.end_headers(); self.wfile.write(b)
    def auth(self, body):
        host = self.headers.get("X-Hub-Host", ""); ts = self.headers.get("X-Hub-Ts", "0"); sig = self.headers.get("X-Hub-Sig", "")
        t = tokens().get(host)
        try: ok_t = abs(time.time() - float(ts)) <= 300
        except ValueError: ok_t = False
        if not t or not ok_t: return None
        want = hmac.new(t.encode(), ("%s\n%s\n%s\n%s" % (self.command, self.path, ts, hashlib.sha256(body).hexdigest())).encode(), hashlib.sha256).hexdigest()
        return host if hmac.compare_digest(want, sig) else None
    def do_GET(self): self.handle_any(b"")
    def do_POST(self):
        n = int(self.headers.get("Content-Length", "0") or 0)
        if n > MAXB: return self.out(413, {"err": "size"})
        self.handle_any(self.rfile.read(n))
    def handle_any(self, body):
        u = urlsplit(self.path); q = {k: v[0] for k, v in parse_qs(u.query).items()}; p = u.path
        if p == "/health": return self.out(200, {"ok": 1, "t": time.time()})
        host = self.auth(body)
        if not host: return self.out(401, {"err": "auth"})
        try: j = json.loads(body) if body else {}
        except ValueError: return self.out(400, {"err": "json"})
        c = db(); now = time.time()
        try:
            if p == "/msg" and self.command == "POST":
                with cv:
                    cur = c.execute("insert into msg(ts,src,dst,kind,ref,body) values(?,?,?,?,?,?)", (now, host, j.get("to", "*"), j.get("kind", ""), j.get("ref", ""), json.dumps(j.get("body"), ensure_ascii=False)))
                    c.commit(); cv.notify_all()
                return self.out(200, {"seq": cur.lastrowid})
            if p == "/msg":
                after = int(q.get("after", 0)); wait = min(float(q.get("wait", 0)), 50); to = q.get("to", host); end = now + wait
                while True:
                    rows = c.execute("select seq,ts,src,dst,kind,ref,body from msg where seq>? and (dst=? or dst='*') and src!=? order by seq limit 200", (after, to, host if q.get("echo") != "1" else "")).fetchall()
                    if rows or time.time() >= end: break
                    with cv: cv.wait(timeout=max(0.1, min(5, end - time.time())))
                last = c.execute("select coalesce(max(seq),0) from msg").fetchone()[0]
                return self.out(200, {"msgs": [[r[0], r[1], r[2], r[3], r[4], r[5], json.loads(r[6])] for r in rows], "last": last})
            if p == "/seq":
                c.execute("begin immediate"); c.execute("insert into ctr values(?,?) on conflict(name) do update set n=max(n+1,?)", (j["name"], int(j.get("floor", 0)) + 1, int(j.get("floor", 0)) + 1))
                n = c.execute("select n from ctr where name=?", (j["name"],)).fetchone()[0]; c.commit(); return self.out(200, {"name": j["name"], "n": n})
            if p == "/job" and self.command == "POST":
                cur = c.execute("insert into job(ts,src,spec,state) values(?,?,?,'open')", (now, host, json.dumps(j, ensure_ascii=False))); c.commit()
                with cv: cv.notify_all()
                return self.out(200, {"id": cur.lastrowid})
            if p == "/job":
                c.execute("update job set state='open',holder=null where state='leased' and lease<?", (now,)); c.commit()
                rows = c.execute("select id,ts,src,spec,state,holder,lease,res from job where state=? order by id", (q.get("state", "open"),)).fetchall()
                return self.out(200, {"jobs": [[r[0], r[1], r[2], json.loads(r[3]), r[4], r[5], r[6], json.loads(r[7]) if r[7] else None] for r in rows]})
            if p == "/job/claim":
                c.execute("begin immediate"); c.execute("update job set state='open',holder=null where state='leased' and lease<?", (now,))
                until = now + float(j.get("ttl", 3600)); n = c.execute("update job set state='leased',holder=?,lease=? where id=? and (state='open' or holder=?)", (host, until, j["id"], host)).rowcount; c.commit()
                return self.out(200, {"ok": bool(n), "lease_until": until})
            if p == "/job/done":
                n = c.execute("update job set state='done',res=? where id=? and holder=?", (json.dumps(j.get("res"), ensure_ascii=False), j["id"], host)).rowcount; c.commit()
                with cv: cv.notify_all()
                return self.out(200, {"ok": bool(n)})
            if p == "/beat":
                c.execute("insert into beat values(?,?,?) on conflict(host) do update set ts=?,state=?", (host, now, json.dumps(j.get("state")), now, json.dumps(j.get("state")))); c.commit()
                return self.out(200, {"peers": {r[0]: [r[1], json.loads(r[2])] for r in c.execute("select host,ts,state from beat")}, "t": now})
            if p == "/lock":
                c.execute("begin immediate"); r = c.execute("select holder,until from lock where name=?", (j["name"],)).fetchone()
                if r and r[1] > now and r[0] != host: c.commit(); return self.out(200, {"ok": False, "holder": r[0], "until": r[1]})
                c.execute("insert into lock values(?,?,?) on conflict(name) do update set holder=?,until=?", (j["name"], host, now + float(j.get("ttl", 600)), host, now + float(j.get("ttl", 600)))); c.commit()
                return self.out(200, {"ok": True, "holder": host})
            if p == "/unlock":
                c.execute("delete from lock where name=? and holder=?", (j["name"], host)); c.commit(); return self.out(200, {"ok": True})
            return self.out(404, {"err": "path"})
        except (KeyError, ValueError, TypeError) as e:
            return self.out(400, {"err": str(e)})
        finally: c.close()
if __name__ == "__main__":
    init(); port = int(sys.argv[1]) if len(sys.argv) > 1 else 9041
    ThreadingHTTPServer(("127.0.0.1", port), H).serve_forever()
