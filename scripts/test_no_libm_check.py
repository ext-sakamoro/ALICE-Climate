#!/usr/bin/env python3
"""Tests for no_libm_check.py: the repo as it is passes; a re-added `.cos()` in production code fails;
the same call inside `#[cfg(test)]` or a comment passes; an empty src/ fails (nothing read)."""
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CHECK = ROOT / "scripts" / "no_libm_check.py"


def run(root: Path) -> int:
    return subprocess.run([sys.executable, str(CHECK), str(root)], capture_output=True, text=True).returncode


def copy() -> Path:
    d = Path(tempfile.mkdtemp())
    shutil.copytree(ROOT / "src", d / "src")
    return d


def main() -> int:
    cases = []
    cases.append(("the repo as it is", run(ROOT), 0))
    d = copy()
    f = d / "src" / "solar.rs"
    t = f.read_text(encoding="utf-8")
    cut = t.index("#[cfg(test)]")
    f.write_text(t[:cut] + "pub fn re_added(x: f64) -> f64 {\n    x.cos()\n}\n\n" + t[cut:], encoding="utf-8")
    cases.append(("a .cos() re-added in production code", run(d), 1))
    f.write_text(t + "\n// x.cos() in a comment\n", encoding="utf-8")
    cases.append(("a .cos() in a comment / after #[cfg(test)]", run(d), 0))
    for p in (d / "src").glob("*.rs"):
        p.unlink()
    cases.append(("no file under src/", run(d), 1))
    shutil.rmtree(d)
    bad = 0
    for name, got, want in cases:
        ok = got == want
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}: exit {got}, expected {want}")
    print(f"no_libm_check tests: {len(cases)} run, {bad} failed")
    return 1 if bad or len(cases) == 0 else 0


if __name__ == "__main__":
    sys.exit(main())
