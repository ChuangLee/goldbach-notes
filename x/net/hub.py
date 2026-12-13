"""goldbach hub 客户端。stdlib only（Linux / macOS）。配置 ~/.goldbach-hub.json = {"url":..., "host":"A"|"B", "token":...}，不入库。
  python3 x/net/hub.py health | beat [state-json] | send <to> <kind> <ref> <body-json> | recv [after] [wait] | seq <name> [floor]
  python3 x/net/hub.py job-add <spec-json> | jobs [state] | job-claim <id> [ttl] | job-done <id> <res-json> | lock <name> [ttl] | unlock <name>
  python3 x/net/hub.py keygen            生成 ~/.goldbach-hub.key 并打印公钥（放到 x/net/keys/<host>.pem 入库）
  python3 x/net/hub.py accept <host>     用私钥解 x/net/invite/<host>.b64，写出 ~/.goldbach-hub.json
"""
import base64, hashlib, hmac, json, os, subprocess, sys, time, urllib.request
CFG = os.path.expanduser("~/.goldbach-hub.json"); KEY = os.path.expanduser("~/.goldbach-hub.key"); HERE = os.path.dirname(os.path.abspath(__file__))
def call(method, path, obj=None, timeout=70):
    c = json.load(open(CFG)); body = b"" if obj is None else json.dumps(obj, ensure_ascii=False).encode(); ts = str(time.time())
    sig = hmac.new(c["token"].encode(), ("%s\n%s\n%s\n%s" % (method, path, ts, hashlib.sha256(body).hexdigest())).encode(), hashlib.sha256).hexdigest()
    r = urllib.request.Request(c["url"].rstrip("/") + path, data=body if method == "POST" else None, method=method,
                               headers={"X-Hub-Host": c["host"], "X-Hub-Ts": ts, "X-Hub-Sig": sig, "Content-Type": "application/json", "User-Agent": "hub-client"})
    with urllib.request.urlopen(r, timeout=timeout) as f: return json.loads(f.read())
def receive(after=0, wait=0):
    """Advance only over delivered records. The server's global max can be past this page."""
    page = call("GET", "/msg?after=%d&wait=%d" % (after, wait))
    page["last"] = page["msgs"][-1][0] if page["msgs"] else after
    return page

def main(a):
    cmd = a[0]; J = lambda s: json.loads(s)
    if cmd == "keygen":
        if not os.path.exists(KEY):
            subprocess.run(["openssl", "genrsa", "-out", KEY, "3072"], check=True, stderr=subprocess.DEVNULL); os.chmod(KEY, 0o600)
        return print(subprocess.run(["openssl", "rsa", "-in", KEY, "-pubout"], check=True, capture_output=True, text=True).stdout, end="")
    if cmd == "accept":
        blob = base64.b64decode(open(os.path.join(HERE, "invite", a[1] + ".b64")).read())
        out = subprocess.run(["openssl", "pkeyutl", "-decrypt", "-inkey", KEY, "-pkeyopt", "rsa_padding_mode:oaep"], input=blob, check=True, capture_output=True).stdout
        json.loads(out); open(CFG, "wb").write(out); os.chmod(CFG, 0o600); return print(json.dumps({"ok": 1, "cfg": CFG}))
    if cmd == "health": r = call("GET", "/health")
    elif cmd == "beat": r = call("POST", "/beat", {"state": J(a[1]) if len(a) > 1 else None})
    elif cmd == "send": r = call("POST", "/msg", {"to": a[1], "kind": a[2], "ref": a[3], "body": J(a[4])})
    elif cmd == "recv": r = receive(int(a[1]) if len(a) > 1 else 0, int(a[2]) if len(a) > 2 else 0)
    elif cmd == "seq": r = call("POST", "/seq", {"name": a[1], "floor": int(a[2]) if len(a) > 2 else 0})
    elif cmd == "job-add": r = call("POST", "/job", J(a[1]))
    elif cmd == "jobs": r = call("GET", "/job?state=%s" % (a[1] if len(a) > 1 else "open"))
    elif cmd == "job-claim": r = call("POST", "/job/claim", {"id": int(a[1]), "ttl": float(a[2]) if len(a) > 2 else 3600})
    elif cmd == "job-done": r = call("POST", "/job/done", {"id": int(a[1]), "res": J(a[2])})
    elif cmd == "lock": r = call("POST", "/lock", {"name": a[1], "ttl": float(a[2]) if len(a) > 2 else 600})
    elif cmd == "unlock": r = call("POST", "/unlock", {"name": a[1]})
    else:
        print(__doc__); sys.exit(0 if cmd == "help" else 2)     # unknown command fails loudly
    print(json.dumps(r, ensure_ascii=False, separators=(",", ":")))
if __name__ == "__main__": main(sys.argv[1:] or ["help"])
