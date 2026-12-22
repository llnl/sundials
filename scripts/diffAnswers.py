#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# SUNDIALS Copyright Start
# Copyright (c) 2025-2026, Lawrence Livermore National Security,
# University of Maryland Baltimore County, and the SUNDIALS contributors.
# Copyright (c) 2013-2025, Lawrence Livermore National Security
# and Southern Methodist University.
# Copyright (c) 2002-2013, Lawrence Livermore National Security.
# All rights reserved.
#
# See the top-level LICENSE and NOTICE files for details.
#
# SPDX-License-Identifier: BSD-3-Clause
# SUNDIALS Copyright End
# -----------------------------------------------------------------------------
"""Diff SUNDIALS oracle answer files with numeric-aware and/or unified modes.

Supports comparing:
  1. Two Git refs containing ``test/answers.manifest.json`` (default), pulling
     only changed target bundles from ``ghcr.io`` (or the local cache).
  2. Two local directories directly via ``--old-dir`` and ``--new-dir``.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass, field
import difflib
import json
import math
from pathlib import Path
import re
import subprocess
import sys

# Ensure sibling import works when invoked from any directory
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import answersStore  # noqa: E402

# Tokenize signed floats (with optional exponent), signed ints, or non-whitespace chunks
NUMBER_RE = re.compile(r"^[+-]?(?:(?:\d+\.\d*|\.\d+)(?:[eEdD][+-]?\d+)?|\d+[eEdD][+-]?\d+)$")
INT_RE = re.compile(r"^[+-]?\d+$")
NONFINITE_RE = re.compile(r"^[+-]?(?:nan|inf|infinity)$", re.IGNORECASE)
TOKEN_RE = re.compile(r"[^\s=,;:\[\]()]+")


@dataclass
class FileDiff:
    target: str
    filename: str
    status: str  # "added", "removed", "modified"
    old_lines: int = 0
    new_lines: int = 0
    changed_lines: int = 0
    float_diffs: int = 0
    max_abs_diff: float | None = None
    max_rel_diff: float | None = None
    int_changes: list[str] = field(default_factory=list)
    text_only_lines: int = 0
    new_nonfinite: int = 0
    unified_diff: str = ""


def _parse_float(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def compute_numeric_stats(old_text: str, new_text: str) -> dict:
    """Compute numeric-aware diff metrics between two oracle text files."""
    old_lines = old_text.splitlines()
    new_lines = new_text.splitlines()

    matcher = difflib.SequenceMatcher(a=old_lines, b=new_lines, autojunk=False)
    changed_lines = 0
    float_diffs = 0
    max_abs_diff: float | None = None
    max_rel_diff: float | None = None
    int_changes: list[str] = []
    text_only_lines = 0

    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue

        old_chunk = old_lines[i1:i2]
        new_chunk = new_lines[j1:j2]
        changed_lines += max(len(old_chunk), len(new_chunk))

        if tag == "replace":
            pair_count = min(len(old_chunk), len(new_chunk))
            for k in range(pair_count):
                o_line = old_chunk[k]
                n_line = new_chunk[k]
                o_toks = TOKEN_RE.findall(o_line)
                n_toks = TOKEN_RE.findall(n_line)
                if len(o_toks) != len(n_toks):
                    text_only_lines += 1
                    continue

                line_has_numeric = False
                line_has_text = False
                for ot, nt in zip(o_toks, n_toks):
                    if ot == nt:
                        continue
                    if NUMBER_RE.match(ot) and NUMBER_RE.match(nt):
                        line_has_numeric = True
                        ov = _parse_float(ot)
                        nv = _parse_float(nt)
                        if math.isnan(ov) or math.isnan(nv) or math.isinf(ov) or math.isinf(nv):
                            text_only_lines += 1
                            continue
                        abs_d = abs(nv - ov)
                        denom = max(abs(ov), abs(nv))
                        rel_d = abs_d / denom if denom > 0.0 else 0.0
                        float_diffs += 1
                        if max_abs_diff is None or abs_d > max_abs_diff:
                            max_abs_diff = abs_d
                        if max_rel_diff is None or rel_d > max_rel_diff:
                            max_rel_diff = rel_d
                    elif INT_RE.match(ot) and INT_RE.match(nt):
                        line_has_numeric = True
                        label = _guess_int_label(o_line, ot)
                        if len(int_changes) < 20:
                            entry = f"{label}: {ot} -> {nt}" if label else f"{ot} -> {nt}"
                            int_changes.append(entry)
                    else:
                        line_has_text = True
                if not line_has_numeric and line_has_text:
                    text_only_lines += 1

            if len(old_chunk) != len(new_chunk):
                text_only_lines += abs(len(old_chunk) - len(new_chunk))
        else:
            text_only_lines += max(len(old_chunk), len(new_chunk))

    return {
        "old_lines": len(old_lines),
        "new_lines": len(new_lines),
        "changed_lines": changed_lines,
        "float_diffs": float_diffs,
        "max_abs_diff": max_abs_diff,
        "max_rel_diff": max_rel_diff,
        "int_changes": int_changes,
        "text_only_lines": text_only_lines,
    }


def count_nonfinite(text: str) -> int:
    """Count NaN and Inf values in an answer file."""
    return sum(1 for tok in TOKEN_RE.findall(text) if NONFINITE_RE.match(tok))


def _guess_int_label(line: str, value: str) -> str:
    """Try to extract a short preceding label like 'nst' from 'nst = 57'."""
    m = re.search(rf"([A-Za-z_][A-Za-z0-9_]*)\s*[:=]\s*{re.escape(value)}\b", line)
    return m.group(1) if m else ""


def compute_unified_diff(
    old_text: str, new_text: str, fromfile: str, tofile: str, context: int = 3
) -> str:
    diff_lines = difflib.unified_diff(
        old_text.splitlines(keepends=True),
        new_text.splitlines(keepends=True),
        fromfile=fromfile,
        tofile=tofile,
        n=context,
    )
    return "".join(diff_lines)


def diff_file_pair(
    target: str,
    filename: str,
    old_path: Path | None,
    new_path: Path | None,
    mode: str,
    context: int,
) -> FileDiff | None:
    if old_path is None and new_path is None:
        return None

    old_text = old_path.read_text(encoding="utf-8", errors="replace") if old_path else ""
    new_text = new_path.read_text(encoding="utf-8", errors="replace") if new_path else ""

    if old_path is not None and new_path is not None and old_text == new_text:
        return None

    if old_path is None:
        status = "added"
    elif new_path is None:
        status = "removed"
    else:
        status = "modified"

    fd = FileDiff(
        target=target,
        filename=filename,
        status=status,
        old_lines=len(old_text.splitlines()),
        new_lines=len(new_text.splitlines()),
    )

    fd.new_nonfinite = max(0, count_nonfinite(new_text) - count_nonfinite(old_text))

    if mode in ("numeric", "both"):
        if status == "modified":
            stats = compute_numeric_stats(old_text, new_text)
            fd.changed_lines = stats["changed_lines"]
            fd.float_diffs = stats["float_diffs"]
            fd.max_abs_diff = stats["max_abs_diff"]
            fd.max_rel_diff = stats["max_rel_diff"]
            fd.int_changes = stats["int_changes"]
            fd.text_only_lines = stats["text_only_lines"]
        else:
            fd.changed_lines = max(fd.old_lines, fd.new_lines)

    if mode in ("unified", "both"):
        fromfile = f"a/{target}/{filename}" if old_path else "/dev/null"
        tofile = f"b/{target}/{filename}" if new_path else "/dev/null"
        fd.unified_diff = compute_unified_diff(
            old_text, new_text, fromfile, tofile, context=context
        )

    return fd


def load_manifest_at_ref(git_ref: str, manifest_rel: str) -> dict:
    # A bad ref is an error; only a valid commit without a manifest is "empty"
    proc = subprocess.run(
        ["git", "rev-parse", "--verify", "--quiet", "--end-of-options", f"{git_ref}^{{commit}}"],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise ValueError(f"Invalid or unavailable git ref: {git_ref!r}")
    commit = proc.stdout.strip()

    listing = subprocess.run(
        ["git", "ls-tree", "--full-tree", "--name-only", commit, "--", manifest_rel],
        capture_output=True,
        text=True,
        check=True,
    )
    if not listing.stdout.strip():
        # No manifest at this commit (initial rollout)
        return {
            "schema_version": answersStore.SCHEMA_VERSION,
            "registry": answersStore.DEFAULT_REGISTRY,
            "targets": {},
        }
    proc = subprocess.run(
        ["git", "show", f"{commit}:{manifest_rel}"],
        capture_output=True,
        text=True,
        check=True,
    )
    return answersStore.validate_manifest(json.loads(proc.stdout))


def diff_directories(
    old_dir: Path,
    new_dir: Path,
    target: str,
    mode: str,
    context: int,
    test_filter: set[str],
) -> list[FileDiff]:
    old_files = answersStore.collect_answer_files(old_dir) if old_dir.is_dir() else {}
    new_files = answersStore.collect_answer_files(new_dir) if new_dir.is_dir() else {}
    all_names = sorted(set(old_files) | set(new_files))

    results: list[FileDiff] = []
    for name in all_names:
        if test_filter and name not in test_filter and Path(name).name not in test_filter:
            continue
        fd = diff_file_pair(target, name, old_files.get(name), new_files.get(name), mode, context)
        if fd is not None:
            results.append(fd)
    return results


def diff_manifests(
    old_manifest: dict,
    new_manifest: dict,
    cache_dir: Path,
    mode: str,
    context: int,
    target_filter: set[str],
    test_filter: set[str],
) -> list[FileDiff]:
    old_targets = old_manifest.get("targets", {})
    new_targets = new_manifest.get("targets", {})
    all_targets = sorted(set(old_targets) | set(new_targets))

    results: list[FileDiff] = []
    for target in all_targets:
        if target_filter and target not in target_filter:
            continue

        old_entry = old_targets.get(target)
        new_entry = new_targets.get(target)

        if (
            old_entry
            and new_entry
            and old_entry.get("bundle_sha256") == new_entry.get("bundle_sha256")
        ):
            continue

        old_hashes = old_entry.get("files", {}) if old_entry else {}
        new_hashes = new_entry.get("files", {}) if new_entry else {}
        all_files = sorted(set(old_hashes) | set(new_hashes))

        # Only fetch bundles if at least one matching file differs
        changed_files = [
            f
            for f in all_files
            if old_hashes.get(f) != new_hashes.get(f)
            and (not test_filter or f in test_filter or Path(f).name in test_filter)
        ]
        if not changed_files:
            continue

        old_dir = (
            answersStore.ensure_target_extracted(
                old_entry,
                old_manifest.get("registry", answersStore.DEFAULT_REGISTRY),
                cache_dir,
            )
            if old_entry
            else None
        )
        new_dir = (
            answersStore.ensure_target_extracted(
                new_entry,
                new_manifest.get("registry", answersStore.DEFAULT_REGISTRY),
                cache_dir,
            )
            if new_entry
            else None
        )

        for name in changed_files:
            o_path = (old_dir / name) if (old_dir and name in old_hashes) else None
            n_path = (new_dir / name) if (new_dir and name in new_hashes) else None
            fd = diff_file_pair(target, name, o_path, n_path, mode, context)
            if fd is not None:
                results.append(fd)

    return results


def _fmt_float(val: float | None) -> str:
    return "—" if val is None else f"{val:.3e}"


def _escape_md_cell(text: str) -> str:
    """Escape characters that could break or spoof Markdown table cells."""
    return (
        text.replace("&", "&amp;")
        .replace("\r", " ")
        .replace("\n", " ")
        .replace("|", "\\|")
        .replace("`", "&#96;")
        .replace("[", "&#91;")
        .replace("]", "&#93;")
        .replace("@", "&#64;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def _markdown_fence(content: str) -> str:
    """Return a backtick fence strictly longer than any run of backticks in content."""
    longest = max((len(m.group(0)) for m in re.finditer(r"`+", content)), default=0)
    return "`" * max(3, longest + 1)


def format_text(diffs: list[FileDiff], mode: str) -> str:
    if not diffs:
        return "No oracle answer differences found."

    lines: list[str] = []
    if mode in ("numeric", "both"):
        for fd in diffs:
            header = f"[{fd.status}] {fd.target}/{fd.filename}"
            if fd.status == "modified":
                parts = [
                    f"lines={fd.changed_lines}",
                    f"text_diffs={fd.text_only_lines}",
                    f"new_nonfinite={fd.new_nonfinite}",
                    f"float_diffs={fd.float_diffs}",
                    f"max_abs={_fmt_float(fd.max_abs_diff)}",
                    f"max_rel={_fmt_float(fd.max_rel_diff)}",
                ]
                if fd.int_changes:
                    parts.append(f"int_changes=[{', '.join(fd.int_changes[:5])}]")
                lines.append(f"{header}  ({', '.join(parts)})")
            else:
                lines.append(f"{header}  (lines={fd.changed_lines})")

    if mode in ("unified", "both"):
        if lines:
            lines.append("")
        for fd in diffs:
            if fd.unified_diff:
                lines.append(fd.unified_diff.rstrip("\n"))
    return "\n".join(lines)


def format_markdown(
    diffs: list[FileDiff],
    mode: str,
    max_inline_bytes: int,
    full_diff_name: str | None = None,
) -> str:
    diffs = sorted(diffs, key=lambda fd: fd.new_nonfinite == 0)
    lines: list[str] = [
        "<!-- sundials-answers-diff -->",
        "### Oracle Answer Diff Summary",
        "",
    ]
    if not diffs:
        lines.append("No oracle answer differences found.")
        return "\n".join(lines)

    nonfinite = [fd for fd in diffs if fd.new_nonfinite]
    if nonfinite:
        lines += [
            f"**Warning: {len(nonfinite)} file(s) contain new NaN or Inf values.**",
            "",
        ]

    if mode in ("numeric", "both"):
        lines.append(
            "| Target | File | Status | Lines | Text Δs | New NaN/Inf | Float Δs | Max Abs Δ | Max Rel Δ | Int Changes |"
        )
        lines.append("| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |")
        for fd in diffs:
            int_summary = ", ".join(fd.int_changes[:3])
            if len(fd.int_changes) > 3:
                int_summary += f" (+{len(fd.int_changes) - 3} more)"
            if not int_summary:
                int_summary = "—"
            safe_target = _escape_md_cell(fd.target)
            safe_file = _escape_md_cell(fd.filename)
            safe_int = _escape_md_cell(int_summary)
            lines.append(
                f"| <code>{safe_target}</code> | <code>{safe_file}</code> | {fd.status} | {fd.changed_lines} "
                f"| {fd.text_only_lines if fd.status == 'modified' else '—'} "
                f"| {f'**{fd.new_nonfinite}**' if fd.new_nonfinite else '0'} "
                f"| {fd.float_diffs if fd.status == 'modified' else '—'} "
                f"| `{_fmt_float(fd.max_abs_diff)}` | `{_fmt_float(fd.max_rel_diff)}` "
                f"| {safe_int} |"
            )
        lines.append("")

    if mode in ("unified", "both"):
        used_bytes = sum(len(line.encode("utf-8")) + 1 for line in lines)
        truncated = False
        for fd in diffs:
            if not fd.unified_diff:
                continue
            body = fd.unified_diff.rstrip("\n")
            fence = _markdown_fence(body)
            safe_label = _escape_md_cell(f"{fd.target}/{fd.filename}")
            block = "\n".join(
                [
                    "<details>",
                    f"<summary><code>{safe_label}</code> ({fd.status})</summary>",
                    "",
                    f"{fence}diff",
                    body,
                    fence,
                    "</details>",
                    "",
                ]
            )
            block_bytes = len(block.encode("utf-8"))
            if used_bytes + block_bytes > max_inline_bytes:
                truncated = True
                break
            lines.append(block)
            used_bytes += block_bytes

        if truncated:
            msg = "_Additional unified diffs omitted to stay within PR comment size limits._"
            if full_diff_name:
                msg += f" Download the full patch from workflow artifact `{full_diff_name}`."
            lines.append(msg)

    return "\n".join(lines).rstrip("\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Diff SUNDIALS oracle answers (numeric-aware and/or unified)."
    )
    parser.add_argument(
        "--base",
        default="origin/develop",
        help="Base git ref for manifest diff (default: origin/develop)",
    )
    parser.add_argument(
        "--head",
        default="HEAD",
        help="Head git ref for manifest diff (default: HEAD)",
    )
    parser.add_argument(
        "--manifest",
        default=str(answersStore.DEFAULT_MANIFEST),
        help=f"Manifest path inside git repo (default: {answersStore.DEFAULT_MANIFEST})",
    )
    parser.add_argument("--old-dir", help="Compare local directory directly (bypasses manifest)")
    parser.add_argument("--new-dir", help="Compare local directory directly (bypasses manifest)")
    parser.add_argument(
        "--mode",
        choices=("numeric", "unified", "both"),
        default="both",
        help="Diff mode (default: both)",
    )
    parser.add_argument(
        "--format",
        choices=("text", "markdown", "json"),
        default="text",
        help="Output format (default: text)",
    )
    parser.add_argument(
        "--target",
        action="append",
        default=[],
        help="Filter to specific target key (repeatable)",
    )
    parser.add_argument(
        "--test",
        action="append",
        default=[],
        help="Filter to specific answer file name or relative path (repeatable)",
    )
    parser.add_argument(
        "--context",
        type=int,
        default=3,
        help="Context lines for unified diff (default: 3)",
    )
    parser.add_argument(
        "--max-inline-bytes",
        type=int,
        default=40000,
        help="Max inline markdown size before truncating unified diffs (default: 40000)",
    )
    parser.add_argument(
        "--full-diff-out",
        help="Write the full untruncated unified patch to this file path",
    )
    parser.add_argument(
        "--cache-dir",
        default=str(answersStore.default_cache_dir()),
        help="Local cache directory for pulled bundles",
    )
    parser.add_argument(
        "--fail-on-diff",
        action="store_true",
        help="Exit with status 1 if any differences are detected",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    target_filter = set(args.target)
    test_filter = set(args.test)

    if bool(args.old_dir) != bool(args.new_dir):
        print("Error: --old-dir and --new-dir must be provided together.", file=sys.stderr)
        return 2

    try:
        if args.old_dir and args.new_dir:
            target_label = args.target[0] if args.target else "local"
            diffs = diff_directories(
                Path(args.old_dir),
                Path(args.new_dir),
                target=target_label,
                mode=args.mode,
                context=args.context,
                test_filter=test_filter,
            )
        else:
            old_manifest = load_manifest_at_ref(args.base, args.manifest)
            new_manifest = load_manifest_at_ref(args.head, args.manifest)
            diffs = diff_manifests(
                old_manifest,
                new_manifest,
                cache_dir=Path(args.cache_dir),
                mode=args.mode,
                context=args.context,
                target_filter=target_filter,
                test_filter=test_filter,
            )
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    if args.full_diff_out:
        patch_content = "".join(fd.unified_diff for fd in diffs if fd.unified_diff)
        patch_path = Path(args.full_diff_out)
        patch_path.parent.mkdir(parents=True, exist_ok=True)
        patch_path.write_text(patch_content, encoding="utf-8")

    if args.format == "json":
        print(json.dumps([asdict(fd) for fd in diffs], indent=2))
    elif args.format == "markdown":
        artifact_name = Path(args.full_diff_out).name if args.full_diff_out else None
        print(format_markdown(diffs, args.mode, args.max_inline_bytes, artifact_name))
    else:
        print(format_text(diffs, args.mode))

    if args.fail_on_diff and diffs:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
