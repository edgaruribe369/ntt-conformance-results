# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Create and check a local offline kit from a trusted checkout. No downloads."""
import argparse
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
LAB = HERE.parent
DATA = "studies/2026-12-22"
PUBLIC = "https://github.com/edgaruribe369/ntt-conformance-results/blob/"
REF = "bc257a90f9dd498e7da88b9ec1b855264b900210"
TABS = ("pool-study/observed.csv", "hops-study/observed.json", "retry-study/holdout/cases.json")
INCLUDE = {
    "paired": ("profiles.json", "summary.json"),
    "intersection": ("sizes.json",),
    "checkpoints": ("proof.md", "results.json"),
    "joined": ("summary.json",),
    "policies": ("proof.md", "results.json",),
}


def load(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular file: {path}")
    return path.read_bytes().replace(b"\r\n", b"\n")


def portable(project, name):
    """Keep only repository layout paths and point non-bundled references online."""
    text = load(LAB / project / name).decode("utf-8")
    if name == "paired.py":
        start = text.index("def rebuild(checkout):")
        end = text.index("    sys.path.insert(", start)
        text = text[:start] + 'def rebuild(checkout):\n    root = HERE.parent\n' + text[end:]
    elif name == "joined.py":
        start = text.index("\n", text.index("STUDIES = HERE."))
        end = text.index("EXPECTED = ", start)
        text = text[:start] + "\n" + text[end:]
    elif name == "README.md" and project == "paired":
        text = text.replace("To reproduce the histogram, use a separate",
                            "For the optional histogram rebuild, run the following commands in "
                            "the full repository's paired directory with a separate")
        for file in ("cohorts.py", "published-sha256.json"):
            text = text.replace(f"](../{file})", f"]({PUBLIC}{REF}/release-lab/{file})")
    elif name == "README.md" and project == "joined":
        text = text.replace("in the full repository", "in the extracted kit")
        policy = "retry-study/holdout/README.md"
        text = text.replace(f"](../../{DATA}/{policy})", f"]({PUBLIC}{REF}/{DATA}/{policy})")
    return text.encode("utf-8")


def assemble(studies):
    files = {name: load(HERE / name) for name in ("LICENSE", "verify.py")}
    files["README.md"] = load(HERE / "KIT.md").replace(b"](../", b"](release-lab/")
    for project, extras in INCLUDE.items():
        for name in ("LICENSE", "README.md", project + ".py", f"test_{project}.py", *extras):
            files[f"release-lab/{project}/{name}"] = portable(project, name)
    for item in TABS:
        files[f"{DATA}/{item}"] = load(studies / item)
    files["SHA256SUMS"] = "".join(
        f"{sha256(body).hexdigest()}  {name}\n" for name, body in sorted(files.items())
    ).encode("ascii")
    return files


def archive(files):
    stream = BytesIO()
    # Fixed metadata and ordering. Compare hashes using the same zlib version.
    with ZipFile(stream, "w") as z:
        for name, body in sorted(files.items()):
            info = ZipInfo("convergence-kit/" + name, date_time=(2026, 12, 22, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, body, compress_type=ZIP_DEFLATED, compresslevel=9)
    return stream.getvalue()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--studies", type=Path, default=LAB.parent / DATA,
                    help="Public studies/2026-12-22 directory")
    ap.add_argument("--fair-merge", type=Path, help="Also rebuild the paired counts from source")
    ap.add_argument("--output", type=Path, help="Write a new local ZIP after validation")
    args = ap.parse_args()
    files = assemble(args.studies)
    blob = archive(files)
    if args.fair_merge:
        generated = subprocess.check_output([sys.executable, "-B", "paired.py", "build",
                                             str(args.fair_merge.resolve())], cwd=LAB / "paired")
        if generated.replace(b"\r\n", b"\n") != files["release-lab/paired/profiles.json"]:
            raise ValueError("Paired profile rebuild differs")
        print("Paired profile rebuilt from source", flush=True)
    with TemporaryDirectory() as temp:
        with ZipFile(BytesIO(blob)) as z:
            z.extractall(temp)
        root = Path(temp) / "convergence-kit"
        subprocess.run([sys.executable, "-B", "verify.py"], cwd=root, check=True)
    if args.output:
        with args.output.open("xb") as f:
            f.write(blob)
    print(f"{len(files)} files, {len(blob)} bytes, SHA-256 {sha256(blob).hexdigest()}")


if __name__ == "__main__":
    main()
