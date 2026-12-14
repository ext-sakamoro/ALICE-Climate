#!/usr/bin/env python3
"""Tests for no_libm_check.py: the repo as it is passes; a re-added `.cos()`, `f64::cos(x)`,
`f32::powf` or `.sqrt()` in production code fails, and so does a `.cos()` in production code after the
`#[cfg(test)]` module; the same calls inside the test module or a comment pass; an empty src/ fails."""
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
    f.write_text(t[:cut] + "pub fn re_added(x: f64) -> f64 {\n    f64::cos(x)\n}\n\n" + t[cut:], encoding="utf-8")
    cases.append(("an f64::cos(x) (path form) re-added in production code", run(d), 1))
    f.write_text(t[:cut] + "pub fn re_added(x: f32) -> f32 {\n    f32::powf(x, 2.0)\n}\n\n" + t[cut:], encoding="utf-8")
    cases.append(("an f32::powf (path form) re-added in production code", run(d), 1))
    f.write_text(t[:cut] + "pub fn re_added(x: f64) -> f64 {\n    x.sqrt()\n}\n\n" + t[cut:], encoding="utf-8")
    cases.append(("a .sqrt() re-added in production code", run(d), 1))
    f.write_text(t + "\npub fn after_the_tests(x: f64) -> f64 {\n    x.cos()\n}\n", encoding="utf-8")
    cases.append(("a .cos() in production code after the #[cfg(test)] module", run(d), 1))
    test_mod = t.index("{", cut) + 1
    f.write_text(t[:test_mod] + "\n    fn inside(x: f64) -> f64 { x.cos() + f64::sin(x) }\n" + t[test_mod:], encoding="utf-8")
    cases.append(("a .cos() / f64::sin inside the #[cfg(test)] module", run(d), 0))
    f.write_text(t + "\n// x.cos() in a comment\n", encoding="utf-8")
    cases.append(("a .cos() in a comment", run(d), 0))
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
