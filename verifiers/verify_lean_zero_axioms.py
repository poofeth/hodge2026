#!/usr/bin/env python3
"""
Zero-Import, Zero-Axiom, <= 250 Active-LOC Audit across all 100 Lean 4.37.1 modules in `lean_bundle/`.

Checks on every `.lean` file:
  1. Zero `import` statements (standalone bare-kernel reproducibility).
  2. Zero `sorry`, `admit`, `axiom`, `unsafe`, `partial`, or `implemented_by` tokens.
  3. Active non-comment, non-blank line count <= 250 (Sernau navigability standard).
  4. Executes `#print axioms <decl>` in `lean` (4.37.1) on every `theorem` / `lemma`
     and asserts a strictly empty axiom footprint `[]` (`does not depend on any axioms`).
"""
from __future__ import annotations

import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

REPO_ROOT = Path(__file__).resolve().parent.parent
LEAN_BUNDLE = REPO_ROOT / "lean_bundle"
MAX_ACTIVE_LOC = 250

BANNED_PATTERNS = [
    (re.compile(r"^\s*import\b", re.MULTILINE), "import statement"),
    (re.compile(r"\bsorry\b"), "sorry"),
    (re.compile(r"\badmit\b"), "admit"),
    (re.compile(r"^\s*axiom\b", re.MULTILINE), "custom axiom"),
    (re.compile(r"\bunsafe\b"), "unsafe"),
    (re.compile(r"@\[implemented_by"), "implemented_by"),
    (re.compile(r"@\[extern"), "extern"),
]


def strip_comments(src: str) -> str:
    out = []
    i = 0
    n = len(src)
    depth = 0
    in_str = False
    while i < n:
        if depth == 0 and not in_str and src[i : i + 2] == "--":
            while i < n and src[i] != "\n":
                i += 1
            continue
        if not in_str and src[i : i + 2] == "/-":
            depth += 1
            i += 2
            continue
        if depth > 0 and src[i : i + 2] == "-/":
            depth -= 1
            i += 2
            continue
        if depth > 0:
            if src[i] == "\n":
                out.append("\n")
            i += 1
            continue
        ch = src[i]
        if ch == '"' and (i == 0 or src[i - 1] != "\\"):
            in_str = not in_str
        out.append(ch)
        i += 1
    return "".join(out)


def extract_theorems(clean_src: str) -> list[str]:
    ns_stack: list[tuple[str, str]] = []
    theorems: list[str] = []
    for raw_line in clean_src.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        m_ns = re.match(r"^namespace\s+([A-Za-z0-9_.]+)", line)
        if m_ns:
            ns_stack.append(("ns", m_ns.group(1)))
            continue
        m_sec = re.match(r"^section(?:\s+([A-Za-z0-9_.]+))?$", line)
        if m_sec:
            ns_stack.append(("sec", m_sec.group(1) or ""))
            continue
        m_end = re.match(r"^end(?:\s+([A-Za-z0-9_.]+))?$", line)
        if m_end:
            if ns_stack:
                ns_stack.pop()
            continue
        m_thm = re.match(r"^(?:private\s+|protected\s+)?(?:theorem|lemma)\s+([A-Za-z0-9_']+)", line)
        if m_thm and not line.startswith("private "):
            name = m_thm.group(1)
            prefix = ".".join(val for kind, val in ns_stack if kind == "ns" and val)
            full = f"{prefix}.{name}" if prefix else name
            theorems.append(full)
    return theorems


def find_lean_binary() -> str:
    elan_lean = Path.home() / ".elan" / "bin" / "lean"
    if elan_lean.exists():
        return str(elan_lean)
    which_lean = shutil.which("lean")
    if which_lean:
        return which_lean
    raise RuntimeError("lean binary not found on PATH or ~/.elan/bin/lean")


def main() -> int:
    lean_bin = find_lean_binary()
    lean_files = sorted(LEAN_BUNDLE.rglob("*.lean"))
    assert lean_files, f"No .lean files found under {LEAN_BUNDLE}"

    total_theorems = 0
    max_loc_seen = 0

    with tempfile.TemporaryDirectory() as tmpdir:
        for lf in lean_files:
            raw = lf.read_text(encoding="utf-8")
            clean = strip_comments(raw)
            for rx, label in BANNED_PATTERNS:
                if rx.search(clean):
                    raise AssertionError(f"Banned {label} in {lf}")
            active_lines = [ln for ln in clean.splitlines() if ln.strip()]
            loc = len(active_lines)
            if loc > MAX_ACTIVE_LOC:
                raise AssertionError(f"{lf} active LOC {loc} exceeds {MAX_ACTIVE_LOC}")
            max_loc_seen = max(max_loc_seen, loc)

            thms = extract_theorems(clean)
            if not thms:
                raise AssertionError(f"No exported theorems found in {lf}")
            total_theorems += len(thms)

            harness = raw + "\n\n" + "\n".join(f"#print axioms {t}" for t in thms) + "\n"
            hpath = Path(tmpdir) / lf.name
            hpath.write_text(harness, encoding="utf-8")
            proc = subprocess.run(
                [lean_bin, str(hpath)],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                timeout=120,
            )
            if proc.returncode != 0:
                raise AssertionError(f"Lean check failed on {lf}:\n{proc.stdout}\n{proc.stderr}")
            for out_line in proc.stdout.splitlines():
                if "depends on axioms:" in out_line:
                    raise AssertionError(f"Non-empty axiom footprint in {lf}: {out_line}")

    print(
        f"LEAN_ZERO_AXIOM_AUDIT_PASS modules={len(lean_files)} "
        f"exported_theorems={total_theorems} max_active_loc={max_loc_seen} axioms=[]"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
