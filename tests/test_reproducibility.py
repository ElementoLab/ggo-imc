"""Guards for the manuscript analysis scripts: they must run from any checkout."""
import ast, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPTS = sorted((ROOT / "scripts" / "scratch").glob("*.py")) + sorted((ROOT / "scripts").glob("*.py"))


def test_scripts_parse():
    for f in SCRIPTS:
        ast.parse(f.read_text(encoding="utf-8"), filename=str(f))


def test_no_machine_specific_paths():
    bad = [f.name for f in SCRIPTS if "/Users/" in f.read_text(encoding="utf-8")]
    assert not bad, f"hard-coded user paths in: {bad}"
