"""Audit a local request roster and per-hop TLS observations offline."""
import argparse
import json
from pathlib import Path
import sys

from .core import audit
from .report import render_html


EXIT_CODES = {"MEETS": 0, "BELOW": 1, "UNRESOLVED": 3}


def invalid(message):
    print(json.dumps({"error": message}))
    return 2


class Parser(argparse.ArgumentParser):
    def error(self, message):
        # argparse diagnostics can contain file paths, raw values or private IDs.
        raise SystemExit(invalid("Invalid options. Use --help for the command syntax."))


def main(argv=None):
    parser = Parser(prog="pqaudit", description=__doc__, allow_abbrev=False,
                    epilog="Exit codes are 0 meets, 1 below, 2 invalid and 3 unresolved.")
    parser.add_argument("--roster", required=True, type=Path, help="UTF-8 request roster CSV")
    parser.add_argument("--observations", required=True, type=Path, help="UTF-8 evidence CSV")
    parser.add_argument("--hops", required=True, help="Comma-separated public aliases, e.g. edge,origin")
    parser.add_argument("--target", required=True, help="Required coverage in percent, e.g. 93 or 99.9")
    parser.add_argument("--max-moved", type=int, default=0, metavar="N",
                        help="Maximum reassigned second-hop rows for two hops (default 0)")
    parser.add_argument("--trust-reported", action="store_true",
                        help="Classify reported groups after independently checking their provenance")
    parser.add_argument("--out", type=Path, metavar="NEW_DIR",
                        help="Write report.json and an offline report.html in a new directory")
    args = parser.parse_args(argv)
    try:
        result = audit(args.roster, args.observations, args.hops.split(","), args.target,
                       max_moved=args.max_moved, trust_reported=args.trust_reported)
    except ValueError as exc:
        # The core emits fixed validation messages without customer data.
        return invalid(str(exc))
    except OSError:
        return invalid("Unable to read local CSV inputs.")

    payload = json.dumps(result, indent=2)
    if args.out is not None:
        try:
            report = render_html(result)
            args.out.mkdir(mode=0o700, exist_ok=False)
            for filename, text in [("report.html", report), ("report.json", payload + "\n")]:
                with (args.out / filename).open("x", encoding="utf-8", newline="\n") as stream:
                    stream.write(text)
        except FileExistsError:
            return invalid("The output location already exists. Choose a new directory.")
        except (OSError, ValueError):
            return invalid("Unable to write both reports. Discard any partial output.")
    print(payload)
    return EXIT_CODES[result["decision"]]


if __name__ == "__main__":
    sys.exit(main())
