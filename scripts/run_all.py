"""Run every check script and report which ones pass. Usage: python scripts/run_all.py"""
import pathlib
import subprocess
import sys

here = pathlib.Path(__file__).resolve().parent
scripts = sorted(p for p in here.glob("0*.py"))
failed = []
for script in scripts:
    print(f"=== {script.name} ===", flush=True)
    result = subprocess.run([sys.executable, str(script)], cwd=str(here))
    if result.returncode != 0:
        failed.append(script.name)
    print(flush=True)

if failed:
    print("FAILED: " + ", ".join(failed))
    sys.exit(1)
print(f"All {len(scripts)} check scripts passed.")
