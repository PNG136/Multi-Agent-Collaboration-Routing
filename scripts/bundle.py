#!/usr/bin/env python3
"""Bundle modular C++17 headers + main.cpp with append-only version archiving and verification."""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import List, Tuple

ROOT_DIR = Path(__file__).resolve().parent.parent
SOLVER_HPP = ROOT_DIR / "src" / "solver.hpp"
SRC_FILES = [
    ROOT_DIR / "src" / "input.hpp",
    SOLVER_HPP,
    ROOT_DIR / "src" / "output.hpp",
    ROOT_DIR / "src" / "main.cpp",
]
DEFAULT_OUT = ROOT_DIR / "submit" / "solution.cpp"
HISTORY_DIR = ROOT_DIR / "submit" / "history"
ARCHIVE_DIR = ROOT_DIR / "experiments" / "archive"

CF_MAX_BYTES = 65535
CF_WARN_BYTES = 60000
RE_VERSION = re.compile(r"^v\d{2,}(?:[._-][A-Za-z0-9]+)*$")

RE_PRAGMA_ONCE = re.compile(r"^\s*#\s*pragma\s+once\b")
RE_LOCAL_INCLUDE = re.compile(r'^\s*#\s*include\s*"[^"]+"')
RE_STD_INCLUDE = re.compile(r"^\s*#\s*include\s*<([^>]+)>")
RE_IFDEF_LOCAL = re.compile(r"^\s*#\s*(?:ifdef\s+LOCAL|if\s+defined\s*\(?\s*LOCAL\s*\)?)\s*(?://.*)?$")
RE_IF_DIRECTIVE = re.compile(r"^\s*#\s*(?:if|ifdef|ifndef)\b")
RE_ELSE_DIRECTIVE = re.compile(r"^\s*#\s*else\b")
RE_ELIF_DIRECTIVE = re.compile(r"^\s*#\s*elif\b")
RE_ENDIF_DIRECTIVE = re.compile(r"^\s*#\s*endif\b")


def find_gpp() -> str:
    found = shutil.which("g++")
    if found:
        return found

    if os.name == "nt":
        try:
            import winreg

            for root, subkey in [
                (winreg.HKEY_CURRENT_USER, r"Environment"),
                (
                    winreg.HKEY_LOCAL_MACHINE,
                    r"SYSTEM\CurrentControlSet\Control\Session Manager\Environment",
                ),
            ]:
                try:
                    with winreg.OpenKey(root, subkey) as key:
                        val, _ = winreg.QueryValueEx(key, "Path")
                        for entry in val.split(";"):
                            entry = entry.strip()
                            if not entry:
                                continue
                            candidate = Path(entry) / "g++.exe"
                            if candidate.is_file():
                                os.environ["PATH"] = entry + os.pathsep + os.environ.get("PATH", "")
                                return str(candidate)
                except OSError:
                    pass
        except ImportError:
            pass

    raise RuntimeError("Could not locate 'g++' compiler in PATH or Windows Registry.")


def strip_cpp_comments(code: str) -> str:
    """Safely strip // and /* ... */ comments while preserving string, raw-string, and char literals."""
    out: List[str] = []
    n = len(code)
    i = 0

    while i < n:
        ch = code[i]

        # Raw string literal: R"delim(...)delim" (with optional encoding prefix u8/u/U/L)
        if ch == "R" and i + 1 < n and code[i + 1] == '"':
            j = i + 2
            while j < n and code[j] not in ("(", "\n", "\r"):
                j += 1
            if j < n and code[j] == "(":
                delim = code[i + 2 : j]
                end_seq = ")" + delim + '"'
                k = code.find(end_seq, j + 1)
                if k != -1:
                    end_pos = k + len(end_seq)
                    out.append(code[i:end_pos])
                    i = end_pos
                    continue

        # Normal string literal
        if ch == '"':
            start = i
            i += 1
            while i < n:
                if code[i] == "\\" and i + 1 < n:
                    i += 2
                    continue
                if code[i] == '"':
                    i += 1
                    break
                i += 1
            out.append(code[start:i])
            continue

        # Character literal
        if ch == "'":
            start = i
            i += 1
            while i < n:
                if code[i] == "\\" and i + 1 < n:
                    i += 2
                    continue
                if code[i] == "'":
                    i += 1
                    break
                i += 1
            out.append(code[start:i])
            continue

        # Line comment //
        if ch == "/" and i + 1 < n and code[i + 1] == "/":
            i += 2
            while i < n:
                if code[i] == "\\" and i + 1 < n and code[i + 1] == "\n":
                    i += 2
                    continue
                if code[i] == "\n":
                    break
                i += 1
            continue

        # Block comment /* ... */
        if ch == "/" and i + 1 < n and code[i + 1] == "*":
            i += 2
            has_newline = False
            while i + 1 < n and not (code[i] == "*" and code[i + 1] == "/"):
                if code[i] == "\n":
                    has_newline = True
                i += 1
            if i + 1 < n:
                i += 2
            else:
                i = n
            out.append("\n" if has_newline else " ")
            continue

        out.append(ch)
        i += 1

    return "".join(out)


def compact_code_line(line: str) -> str:
    """Safely collapse redundant horizontal whitespace outside string/char literals on non-preprocessor lines."""
    s = line.strip()
    if not s or s.startswith("#"):
        return s

    out: List[str] = []
    n = len(s)
    i = 0
    in_quote = ""

    while i < n:
        ch = s[i]
        if in_quote:
            out.append(ch)
            if ch == "\\" and i + 1 < n:
                i += 1
                out.append(s[i])
            elif ch == in_quote:
                in_quote = ""
            i += 1
            continue

        if ch in ('"', "'"):
            in_quote = ch
            out.append(ch)
            i += 1
            continue

        if ch in (" ", "\t"):
            while i < n and s[i] in (" ", "\t"):
                i += 1
            if not out or i >= n:
                continue
            prev_ch = out[-1]
            next_ch = s[i]
            # Keep space only when needed to separate identifiers/numbers or avoid token merging (e.g., >>, ++, --, /*)
            is_id = lambda c: c.isalnum() or c == "_"
            if is_id(prev_ch) and is_id(next_ch):
                out.append(" ")
            elif (prev_ch, next_ch) in (
                (">", ">"),
                ("<", "<"),
                ("+", "+"),
                ("-", "-"),
                ("/", "*"),
                ("/", "/"),
                ("&", "&"),
                ("|", "|"),
                (":", ":"),
                ("=", "="),
                ("!", "="),
                ("<", "="),
                (">", "="),
                ("+", "="),
                ("-", "="),
                ("*", "="),
                ("/", "="),
                ("%", "="),
                ("&", "="),
                ("|", "="),
                ("^", "="),
                ("-", ">"),
            ):
                out.append(" ")
            elif prev_ch == ">" and next_ch == "=":
                out.append(" ")
            continue

        out.append(ch)
        i += 1

    return "".join(out)


def collapse_blank_lines(lines: List[str], drop_all_blanks: bool = False) -> List[str]:
    cleaned: List[str] = []
    prev_blank = False
    for raw in lines:
        line = raw.rstrip()
        if not line:
            if drop_all_blanks:
                continue
            if not prev_blank and cleaned:
                cleaned.append("")
                prev_blank = True
        else:
            cleaned.append(line)
            prev_blank = False
    while cleaned and not cleaned[-1]:
        cleaned.pop()
    return cleaned


def process_source_file(src_path: Path, std_headers: set) -> str:
    text = src_path.read_text(encoding="utf-8")
    kept_lines: List[str] = []
    # Stack entries: (is_local_block: bool, skip_active: bool)
    cond_stack: List[Tuple[bool, bool]] = []

    def is_skipping() -> bool:
        return any(skip for _, skip in cond_stack)

    for raw_line in text.splitlines():
        line = raw_line.rstrip()

        if RE_IFDEF_LOCAL.match(line):
            cond_stack.append((True, True))
            continue

        if RE_IF_DIRECTIVE.match(line):
            parent_skip = is_skipping()
            cond_stack.append((False, parent_skip))
            if not parent_skip:
                kept_lines.append(line)
            continue

        if RE_ELSE_DIRECTIVE.match(line):
            if cond_stack:
                is_local, cur_skip = cond_stack.pop()
                parent_skip = is_skipping()
                if is_local:
                    cond_stack.append((True, parent_skip or (not cur_skip)))
                    continue
                cond_stack.append((False, parent_skip))
                if not parent_skip:
                    kept_lines.append(line)
                continue

        if RE_ELIF_DIRECTIVE.match(line):
            if cond_stack and cond_stack[-1][0]:
                # Convert `#elif COND` of a stripped `#ifdef LOCAL` into `#if COND`
                cond_stack.pop()
                parent_skip = is_skipping()
                cond_stack.append((False, parent_skip))
                if not parent_skip:
                    kept_lines.append(re.sub(r"^(\s*#\s*)elif\b", r"\1if", line))
                continue
            if not is_skipping():
                kept_lines.append(line)
            continue

        if RE_ENDIF_DIRECTIVE.match(line):
            if cond_stack:
                is_local, _ = cond_stack.pop()
                if is_local:
                    continue
                if not is_skipping():
                    kept_lines.append(line)
                continue

        if is_skipping():
            continue

        if RE_PRAGMA_ONCE.match(line):
            continue
        if RE_LOCAL_INCLUDE.match(line):
            continue

        m_std = RE_STD_INCLUDE.match(line)
        if m_std and not cond_stack:
            std_headers.add(m_std.group(1).strip())
            continue

        kept_lines.append(line)

    cleaned = collapse_blank_lines(kept_lines, drop_all_blanks=False)
    return "\n".join(cleaned)


def validate_version(version: str) -> str:
    v = version.strip()
    if not RE_VERSION.match(v):
        sys.stderr.write(
            f"[ERROR] Invalid --version '{version}'. Expected format like 'v03' or 'v03_opt' "
            f"(must start with 'v' followed by at least 2 digits).\n"
        )
        sys.exit(1)
    return v


def build_bundled_text(version: str, minify: bool = False) -> str:
    std_headers = set()
    sections: List[Tuple[str, str]] = []

    for src_path in SRC_FILES:
        if not src_path.is_file():
            raise FileNotFoundError(f"Missing required source file: {src_path}")
        body = process_source_file(src_path, std_headers)
        sections.append((src_path.name, body))

    out_lines: List[str] = []
    if not minify:
        out_lines.extend(
            [
                "// Codeforces 2291A - Multi-Agent Collaboration Routing",
                f"// Auto-generated single-file submission bundle (C++17) | Version: {version}",
                "",
            ]
        )

    for hdr in sorted(std_headers):
        out_lines.append(f"#include <{hdr}>")
    if not minify:
        out_lines.append("")

    for filename, body in sections:
        if not minify:
            out_lines.append(f"// ==================== {filename} ====================")
        out_lines.append(body)
        if not minify:
            out_lines.append("")

    bundled_text = "\n".join(out_lines)

    if minify:
        bundled_text = strip_cpp_comments(bundled_text)
        minified_lines = [compact_code_line(ln) for ln in bundled_text.splitlines()]
        minified_lines = collapse_blank_lines(minified_lines, drop_all_blanks=True)
        bundled_text = "\n".join(minified_lines) + "\n"
    else:
        final_lines = collapse_blank_lines(bundled_text.splitlines(), drop_all_blanks=False)
        bundled_text = "\n".join(final_lines) + "\n"

    return bundled_text


def verify_compilation_text(bundled_bytes: bytes, label: str) -> None:
    gpp = find_gpp()
    suffix = ".exe" if os.name == "nt" else ""
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_cpp = Path(tmpdir) / "solution_check.cpp"
        exe_path = Path(tmpdir) / f"solution_check{suffix}"
        tmp_cpp.write_bytes(bundled_bytes)
        cmd = [
            gpp,
            "-O2",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            str(tmp_cpp),
            "-o",
            str(exe_path),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            sys.stderr.write(f"[ERROR] Compilation failed for {label}:\n{res.stderr}\n")
            sys.exit(1)
        if res.stderr.strip():
            sys.stderr.write(f"[WARNING] Compiler emitted diagnostics:\n{res.stderr}\n")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Bundle src/*.hpp + main.cpp into submit/history/solution_<version>.cpp and "
            "submit/solution.cpp, and archive src/solver.hpp -> experiments/archive/solver_<version>.hpp."
        )
    )
    parser.add_argument(
        "--version",
        required=True,
        type=str,
        help="Required append-only version tag (e.g., v03). Refuses to overwrite if already archived.",
    )
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Latest submission output path")
    parser.add_argument(
        "--minify",
        action="store_true",
        help="Strip C++ comments (//, /* ... */) and compact whitespace to shrink submission size",
    )
    parser.add_argument("--no-check", action="store_true", help="Skip compilation check")
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate version, collision checks, size limit, and compilation without writing files",
    )
    args = parser.parse_args()

    version = validate_version(args.version)
    archive_path = ARCHIVE_DIR / f"solver_{version}.hpp"
    history_path = HISTORY_DIR / f"solution_{version}.cpp"

    # Append-only guard: fail before writing anything if either versioned artifact already exists
    collisions = [p for p in (archive_path, history_path) if p.exists()]
    if collisions:
        sys.stderr.write(
            f"[ERROR] Append-Only History Policy violation: version '{version}' already exists:\n"
        )
        for c in collisions:
            sys.stderr.write(f"  - {c}\n")
        sys.stderr.write("Refusing to overwrite existing history files. Choose a new --version tag.\n")
        sys.exit(1)

    if not SOLVER_HPP.is_file():
        sys.stderr.write(f"[ERROR] Missing required file: {SOLVER_HPP}\n")
        sys.exit(1)

    bundled_text = build_bundled_text(version=version, minify=args.minify)
    # LF line endings for deterministic byte count matching Linux/CF judge
    bundled_bytes = bundled_text.replace("\r\n", "\n").encode("utf-8")
    size_bytes = len(bundled_bytes)
    pct = 100.0 * size_bytes / CF_MAX_BYTES
    mode_tag = " [minified]" if args.minify else ""

    print(f"[INFO] Version: {version}{mode_tag}")
    print(f"Size: {size_bytes} / {CF_MAX_BYTES} bytes ({pct:.1f}%)")

    if size_bytes > CF_MAX_BYTES:
        hint = (
            " Try running with --minify or compacting src/solver.hpp."
            if not args.minify
            else " Refactor src/solver.hpp to reduce code size."
        )
        sys.stderr.write(
            f"[ERROR] Bundled solution for {version} exceeds Codeforces source size limit "
            f"({size_bytes} > {CF_MAX_BYTES} bytes).{hint}\n"
            "Aborted without writing history files.\n"
        )
        sys.exit(1)

    if size_bytes > CF_WARN_BYTES:
        hint = (
            " Consider using --minify or trimming src/solver.hpp."
            if not args.minify
            else " Consider trimming src/solver.hpp for more headroom."
        )
        sys.stderr.write(
            f"[WARNING] Bundled solution for {version} exceeds safety threshold "
            f"({size_bytes} > {CF_WARN_BYTES} bytes).{hint}\n"
        )

    if not args.no_check:
        verify_compilation_text(bundled_bytes, label=f"solution_{version}.cpp")
        print("[OK] Compilation check passed: g++ -O2 -std=c++17 -Wall -Wextra")

    if args.dry_run:
        print(f"[DRY-RUN] Verified {version}. Would write:")
        print(f"  - Archive : {archive_path}")
        print(f"  - History : {history_path}")
        print(f"  - Latest  : {args.out}")
        return

    ARCHIVE_DIR.mkdir(parents=True, exist_ok=True)
    HISTORY_DIR.mkdir(parents=True, exist_ok=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)

    # Exclusive create ("xb") enforces append-only semantics even at OS level
    solver_bytes = SOLVER_HPP.read_bytes()
    with archive_path.open("xb") as f_arch:
        f_arch.write(solver_bytes)
    with history_path.open("xb") as f_hist:
        f_hist.write(bundled_bytes)
    with args.out.open("wb") as f_out:
        f_out.write(bundled_bytes)

    print(f"[OK] Archived solver -> {archive_path}")
    print(f"[OK] Saved history   -> {history_path}")
    print(f"[OK] Updated latest  -> {args.out}")
    print(
        f"[NEXT] After submitting {version} to Codeforces, save its 25-test log to "
        f"reports/cf_logs/{version}_cf.txt and append 1 line to reports/cf_logs/versions.md."
    )


if __name__ == "__main__":
    main()
