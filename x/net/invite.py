"""[A] 端：给已入库的公钥 x/net/keys/<host>.pem 发邀请（端点 + 该主机的令牌，RSA-OAEP 加密），写 x/net/invite/<host>.b64。
RUN (root, 服务器上): python3 x/net/invite.py <host>     端点取自 /etc/goldbach-hub/endpoint，令牌写入 /etc/goldbach-hub/tokens.json"""
import base64, json, os, secrets, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); host = sys.argv[1]; T = "/etc/goldbach-hub/tokens.json"
tok = json.load(open(T)); tok.setdefault(host, secrets.token_hex(32)); json.dump(tok, open(T, "w")); os.chmod(T, 0o600)
msg = json.dumps({"url": open("/etc/goldbach-hub/endpoint").read().strip(), "host": host, "token": tok[host]}).encode()
ct = subprocess.run(["openssl", "pkeyutl", "-encrypt", "-pubin", "-inkey", os.path.join(H, "keys", host + ".pem"), "-pkeyopt", "rsa_padding_mode:oaep"], input=msg, check=True, capture_output=True).stdout
open(os.path.join(H, "invite", host + ".b64"), "w").write(base64.b64encode(ct).decode() + "\n"); print("invite written for", host)
