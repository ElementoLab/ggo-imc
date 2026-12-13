"""Verify regenerated outputs against a checksum manifest ("<md5> <path>" per line). Usage: python scripts/check_outputs.py [manifest]"""
import hashlib, pathlib, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
manifest = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "manuscript/nc-v2/repro/stats_outputs.md5"
bad = missing = 0
for line in manifest.read_text().splitlines():
    if not line.strip():
        continue
    want, rel = line.split(None, 1)
    p = ROOT / rel.strip()
    if not p.exists():
        print("MISSING", rel); missing += 1
    elif hashlib.md5(p.read_bytes()).hexdigest() != want:
        print("CHANGED", rel); bad += 1
print(f"{bad} changed, {missing} missing")
sys.exit(1 if bad or missing else 0)
