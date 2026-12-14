#!/usr/bin/env python3
"""The library computes its transcendental functions and square roots with alice-det-math, never with
the platform's libm.

A call such as `x.cos()`, `x.powf(y)` or `f64::cos(x)` on f64 / f32 goes to the platform's math library,
whose last bits differ between operating systems and processors (and a NaN's bits too); the same query
would then give different bits on different machines. This check reads the production code of every
file in src/ and refuses these calls, in the method form and in the path form (`f64::` / `f32::`).
Only the item that follows a `#[cfg(test)]` is skipped (its braces are matched); production code after
it is read. `mul_add` is allowed: a fused multiply-add is correctly rounded on every platform.

usage: no_libm_check.py [root]   exit 0 clean, 1 a call found or no file read
"""
import re
import sys
from pathlib import Path

NAMES = (
    r"sin|cos|tan|asin|acos|atan|atan2|sinh|cosh|tanh|asinh|acosh|atanh|exp|exp2|exp_m1|ln|ln_1p|log|log2|log10"
    r"|powf|powi|hypot|cbrt|sin_cos|sqrt"
)
CALL = re.compile(r"(?:\.|\bf(?:32|64)::)(" + NAMES + r")\(")


def blank(text: str, start: int, end: int) -> str:
    """text with [start, end) replaced by spaces, newlines kept (line numbers stay)"""
    return text[:start] + "".join(c if c == "\n" else " " for c in text[start:end]) + text[end:]


def production_part(text: str) -> str:
    """text with each `#[cfg(test)]` item blanked: up to its `;`, or to the brace matching its first `{`"""
    out = text
    pos = 0
    while True:
        at = out.find("#[cfg(test)]", pos)
        if at < 0:
            return out
        i = at + len("#[cfg(test)]")
        while i < len(out) and out[i] not in "{;":
            i += 1
        if i < len(out) and out[i] == "{":
            depth = 0
            while i < len(out):
                if out[i] == "{":
                    depth += 1
                elif out[i] == "}":
                    depth -= 1
                    if depth == 0:
                        break
                i += 1
        out = blank(out, at, min(i + 1, len(out)))
        pos = at


def scan(root: Path) -> tuple[int, list[str]]:
    files = sorted((root / "src").rglob("*.rs"))
    found = []
    for f in files:
        for n, line in enumerate(production_part(f.read_text(encoding="utf-8")).splitlines(), 1):
            code = line.split("//", 1)[0]
            for m in CALL.finditer(code):
                found.append(f"{f.relative_to(root)}:{n}: {m.group(0)}) goes to the platform's libm; use alice_det_math")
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
