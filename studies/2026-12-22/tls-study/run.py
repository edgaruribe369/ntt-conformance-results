"""Run a bounded local matrix with fresh ephemeral test credentials."""
import argparse
import itertools
import json
from pathlib import Path
import subprocess
import tempfile
import os

HERE = Path(__file__).resolve().parent
GROUPS = {"X25519": 29, "X25519MLKEM768": 4588}
ENV = {key: val for key, val in os.environ.items() if key not in
       ("SSLKEYLOGFILE", "NODE_OPTIONS", "NODE_EXTRA_CA_CERTS", "NODE_TLS_REJECT_UNAUTHORIZED")}


def require(value, context):
    if not value:
        raise ValueError(context)


def matrix(exe, n, client, first, second):
    with tempfile.TemporaryDirectory() as td:
        cert = str(Path(td) / "local.pem")
        args = [str(exe), "server", cert, str(n)]
        with subprocess.Popen(args, stdout=subprocess.PIPE, text=True, env=ENV) as server:
            try:
                port = str(json.loads(server.stdout.readline())["port"])
                command = ([str(exe), "client", cert, str(n), port, first, second]
                           if client == "go" else
                           ["node", str(HERE/"client.js"), port, cert, first, str(n), second])
                # Read both streams concurrently, including for pipes with small buffers.
                with subprocess.Popen(command, stdout=subprocess.PIPE, text=True, env=ENV) as peer:
                    try:
                        for index in range(2*n):
                            s = json.loads(server.stdout.readline())
                            c = json.loads(peer.stdout.readline())
                            pair, seq = index // 2 + 1, index % 2
                            wanted = (first, second)[seq]
                            require(s["pair"] == c["pair"] == pair, "sequence mismatch")
                            require(c["protocol"] == "TLSv1.3" and c["echo"] and c["verified"], "client")
                            require(s["cipher"] == c["cipher"], "cipher mismatch")
                            require(s["psk"] == s["resumed"] == c["resumed"] == bool(seq), "resumption")
                            require(s["group"] == wanted and s["share"] == GROUPS[wanted], "current group")
                            yield dict(server=s["runtime"], client=c["runtime"], first=first,
                                       second=second, pair=pair, slot=seq+1, version=c["protocol"],
                                       resumed=c["resumed"], cipher=c["cipher"], server_group=s["group"],
                                       client_group=c["group"], current_share=s["share"],
                                       selected_psk=s["psk"], verified=c["verified"], echo=c["echo"])
                        require(peer.wait(timeout=12) == 0 and not peer.stdout.read(), "client exit")
                    finally:
                        if peer.poll() is None:
                            peer.kill()
                require(server.wait(timeout=12) == 0 and not server.stdout.read(), "server exit")
            finally:
                if server.poll() is None:
                    server.kill()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binaries", type=Path, nargs="+")
    ap.add_argument("--pairs", type=int, default=16, choices=range(1,101), metavar="N")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = []
    for exe, client, first, second in itertools.product(args.binaries, ("go","node"), GROUPS, GROUPS):
        data = list(matrix(exe.resolve(), args.pairs, client, first, second))
        print(data[0]["server"], client, first, "->", second, len(data), "connections")
        rows += data
    with args.out.open("x",encoding="utf-8") as f:
        for r in rows:
            print(json.dumps(r, sort_keys=True),file=f)


if __name__ == "__main__":
    main()
