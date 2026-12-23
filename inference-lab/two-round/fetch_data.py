# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Download the original public CLINC data at one revision. No credentials."""
import hashlib
import urllib.request
from train import DATA, HASHES, REV, read

if __name__ == "__main__":
    DATA.mkdir(exist_ok=True)
    for name, expected in HASHES.items():
        path = DATA / name
        if not path.exists():
            url = f"https://raw.githubusercontent.com/clinc/oos-eval/{REV}/data/{name}"
            with urllib.request.urlopen(url,timeout=60) as stream:
                data = stream.read()
            if hashlib.sha1(b'blob %d\0' % len(data) + data).hexdigest()!=expected:
                raise ValueError(f"Unexpected upstream content for {name}")
            with path.open("xb") as file:
                file.write(data)
        read(name)
        print("Verified",name,expected)
