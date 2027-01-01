"""Run all test suites:  python3 tests/run_all.py

Each suite can also be run by itself.  Two checks need numpy or scipy and are
skipped if these are not installed.  The files reference_checks*.py are
independent computations with the basic functions of the package.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SUITES = ["test_foundation.py", "test_vs_m2.py", "test_review.py", "test_preupload.py",
          "test_december_revision.py", "test_release.py", "test_symmetries.py", "test_hexagons.py",
          "reference_checks.py", "reference_checks_hexagons.py --check-renderer", "test_review_6.py",
          "test_slim_reflection.py"]

if __name__ == "__main__":
    failed = []
    for name in SUITES:
        t = time.time()
        script, *options = name.split()
        r = subprocess.run([sys.executable, os.path.join(HERE, script), *options], capture_output=True, text=True, encoding="utf-8",
                           env={**os.environ, "PYTHONIOENCODING": "utf-8"})
        ok = r.returncode == 0
        print(f"{'ok    ' if ok else 'FAILED'} {script:28s} {time.time() - t:6.1f}s", flush=True)
        if not ok:
            failed.append(name)
            print((r.stdout + r.stderr)[-6000:])
    print("All tests pass." if not failed else f"Failed: {', '.join(failed)}")
    sys.exit(bool(failed))
