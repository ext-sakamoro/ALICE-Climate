#!/usr/bin/env python3
"""The library computes its transcendental functions with alice-det-math, never with the platform's libm.

A method call such as `x.cos()` or `x.powf(y)` on f64 / f32 goes to the platform's math library, whose last
bits differ between operating systems and processors; the same query would then give different bits on
different machines. This check reads the production part of every file in src/ (everything before the first
`#[cfg(test)]`; the tests may compute their expected values another way) and refuses these method calls.
`sqrt` is allowed: IEEE 754 rounds it correctly on every platform, and alice-det-math has no sqrt of its own.
`mul_add` is allowed for the same reason (a fused multiply-add is correctly rounded).

usage: no_libm_check.py [root]   exit 0 clean, 1 a call found or no file read
"""
import re
import sys
from pathlib import Path

CALL = re.compile(
    r"\.(sin|cos|tan|asin|acos|atan|atan2|sinh|cosh|tanh|asinh|acosh|atanh|exp|exp2|exp_m1|ln|ln_1p|log|log2|log10"
    r"|powf|powi|hypot|cbrt|sin_cos)\("
)


def production_part(text: str) -> str:
    cut = text.find("#[cfg(test)]")
    return text if cut < 0 else text[:cut]


def scan(root: Path) -> tuple[int, list[str]]:
    files = sorted((root / "src").rglob("*.rs"))
    found = []
    for f in files:
        for n, line in enumerate(production_part(f.read_text(encoding="utf-8")).splitlines(), 1):
            code = line.split("//", 1)[0]
            for m in CALL.finditer(code):
                found.append(f"{f.relative_to(root)}:{n}: .{m.group(1)}() goes to the platform's libm; use alice_det_math")
    return len(files), found


def main() -> int:
    root = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
    n, found = scan(root)
    if n == 0:
        print("no_libm_check: no file read under src/, the check proves nothing", file=sys.stderr)
        return 1
    for f in found:
        print(f, file=sys.stderr)
    print(f"no_libm_check: {n} files read, {len(found)} platform-libm call(s)")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
