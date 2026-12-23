"""Offline runner. Status 0 means all checks passed, 1 failure, 2 incomplete."""
import argparse
import json
import os
from pathlib import Path
import platform
import ssl
import subprocess
import sys
import unittest
from collections import Counter

sys.dont_write_bytecode = True
base = Path(__file__).resolve().parent


def version(*args):
    try:
        return subprocess.check_output(args, text=True, timeout=10,
                                       stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.SubprocessError):
        return "unavailable"


class Audit(unittest.TextTestResult):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.rows = []

    def record(self,test,status):
        self.rows.append({"id":test.id(), "status":status})

    def addSuccess(self,test):
        self.record(test,"pass")
        super().addSuccess(test)

    def addSkip(self,test,reason):
        self.record(test,"skip")
        super().addSkip(test,reason)

    def addFailure(self,test,err):
        self.record(test,"fail")
        super().addFailure(test,err)

    def addError(self,test,err):
        self.record(test,"error")
        super().addError(test,err)

    def addSubTest(self,test,subtest,err):
        if err:
            self.record(subtest,"failed subtest")
        super().addSubTest(test,subtest,err)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json",type=Path,help="new report filename, existing files protected")
    args = parser.parse_args()
    if args.json and args.json.exists():
        parser.error("choose a new filename so the archived run stays intact")
    env = {"python":platform.python_version(), "os":platform.system(),
           "architecture":platform.machine(), "ssl":ssl.OPENSSL_VERSION,
           "openssl_cli":version(os.environ.get("OPENSSL","openssl"),"version"),
           "node":version("node","--version")}
    suite = unittest.defaultTestLoader.discover(str(base/"tests"))
    total = suite.countTestCases()
    result = unittest.TextTestRunner(verbosity=2,resultclass=Audit).run(suite)
    passed = sum(r['status']=='pass' for r in result.rows)
    status = 1 if not result.wasSuccessful() else 2 if (
        result.skipped or not total or passed != total) else 0
    report = dict(environment=env, planned=total, executed=result.testsRun, passed=passed,
                  complete=status==0, counts=Counter(r["status"] for r in result.rows),
                  skip_reasons=[reason for _,reason in result.skipped], cases=result.rows)
    tls = getattr(sys.modules.get('test_tls'), 'LocalTLSTests', None)
    report["tls_hello_bytes"] = {name:{k:v for k,v in vars(getattr(tls,name)).items()
                                      if k not in ("request","response")}
                                 for name in ("default","control") if hasattr(tls,name)}
    print(json.dumps({k:v for k,v in report.items() if k!="cases"},indent=2))
    if args.json:
        with args.json.open("x",encoding="utf8") as f:
            json.dump(report,f,indent=2)
            f.write("\n")
    return status


if __name__=="__main__":
    sys.exit(main())
