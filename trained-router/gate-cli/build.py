# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Create a portable Python ZIP from an explicit list of public files."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile, ZipInfo

root = Path(__file__).resolve().parent


def build():
    buf = BytesIO()
    with ZipFile(buf, "w") as archive:
        for name in ("__main__.py", "gate.py", "test_gate.py", "LICENSE", "README.md", "build.py"):
            info = ZipInfo(name, date_time=(2026, 12, 22, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, (root / name).read_bytes().replace(b"\r\n", b"\n"))
    return buf.getvalue()


if __name__ == "__main__":
    data = build()
    dest = root / "prediction-gate.zip"
    if dest.exists():
        if dest.read_bytes() != data:
            raise SystemExit("An existing archive differs. Move it aside before rebuilding.")
    else:
        with dest.open("xb") as f:
            f.write(data)
    print(sha256(data).hexdigest(), dest.name)
