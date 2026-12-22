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
"""Manage SUNDIALS oracle answer bundles stored as OCI artifacts in ghcr.io.

Uses a small JSON manifest committed in the repository (default:
``test/answers.manifest.json``) that maps each platform/compiler/precision
target to an immutable ``ghcr.io`` artifact digest and per-file SHA-256 hashes.

Remote push/pull operations shell out to the ``oras`` CLI so no Docker daemon
is required. Local packing, hashing, verification, and cache extraction use
only the Python standard library.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile

SCHEMA_VERSION = 1
DEFAULT_REGISTRY = "ghcr.io/llnl/sundials-answers"
DEFAULT_MANIFEST = Path("test/answers.manifest.json")
ARTIFACT_TYPE = "application/vnd.llnl.sundials.answers.v1"


def default_cache_dir() -> Path:
    xdg = os.environ.get("XDG_CACHE_HOME")
    base = Path(xdg) if xdg else Path.home() / ".cache"
    return base / "sundials-answers"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_answer_files(source_dir: Path, suffix: str = ".out") -> dict[str, Path]:
    """Return sorted relative POSIX paths -> absolute paths for oracle files."""
    if not source_dir.is_dir():
        raise FileNotFoundError(f"Source directory not found: {source_dir}")

    found: dict[str, Path] = {}
    for root, dirs, files in os.walk(source_dir):
        dirs.sort()
        for name in sorted(files):
            if suffix and not name.endswith(suffix):
                continue
            abs_path = Path(root) / name
            rel_path = abs_path.relative_to(source_dir).as_posix()
            found[rel_path] = abs_path
    return found


def build_deterministic_bundle(
    source_dir: Path, out_tarball: Path, suffix: str = ".out"
) -> tuple[str, dict[str, str]]:
    """Create a reproducible .tar.gz bundle and return (bundle_sha256, file_hashes)."""
    files = collect_answer_files(source_dir, suffix=suffix)
    file_hashes: dict[str, str] = {}

    out_tarball.parent.mkdir(parents=True, exist_ok=True)
    with out_tarball.open("wb") as raw_f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_f, mtime=0) as gz_f:
            with tarfile.open(fileobj=gz_f, mode="w", format=tarfile.PAX_FORMAT) as tf:
                for rel_path, abs_path in files.items():
                    data = abs_path.read_bytes()
                    file_hashes[rel_path] = hashlib.sha256(data).hexdigest()

                    info = tarfile.TarInfo(name=rel_path)
                    info.size = len(data)
                    info.mtime = 0
                    info.uid = 0
                    info.gid = 0
                    info.uname = ""
                    info.gname = ""
                    info.mode = 0o644
                    tf.addfile(info, io.BytesIO(data))

    bundle_sha256 = sha256_file(out_tarball)
    return bundle_sha256, file_hashes


def load_manifest(path: Path) -> dict:
    if not path.is_file():
        return {
            "schema_version": SCHEMA_VERSION,
            "registry": DEFAULT_REGISTRY,
            "targets": {},
        }
    with path.open("r", encoding="utf-8") as f:
        data = json.load(f)
    if data.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(
            f"Unsupported manifest schema_version {data.get('schema_version')!r} in {path}"
        )
    data.setdefault("registry", DEFAULT_REGISTRY)
    data.setdefault("targets", {})
    return data


def save_manifest(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    # Sort target keys and file keys for clean, minimal git diffs
    ordered_targets = {}
    for target in sorted(data.get("targets", {})):
        entry = dict(data["targets"][target])
        if "env" in entry and isinstance(entry["env"], dict):
            entry["env"] = dict(sorted(entry["env"].items()))
        if "files" in entry and isinstance(entry["files"], dict):
            entry["files"] = dict(sorted(entry["files"].items()))
        ordered_targets[target] = entry

    out = {
        "schema_version": SCHEMA_VERSION,
        "registry": data.get("registry", DEFAULT_REGISTRY),
        "targets": ordered_targets,
    }
    with path.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")


def require_oras() -> str:
    oras = shutil.which("oras")
    if not oras:
        raise RuntimeError(
            "The 'oras' CLI is required for ghcr.io push/pull operations. "
            "Install it from https://oras.land/docs/installation."
        )
    return oras


def oras_push(registry: str, tag: str, tarball: Path) -> str:
    """Push tarball to OCI registry and return its manifest digest (sha256:...)."""
    oras = require_oras()
    ref = f"{registry}:{tag}"
    cmd = [
        oras,
        "push",
        "--artifact-type",
        ARTIFACT_TYPE,
        "--format",
        "json",
        ref,
        f"{tarball.name}:application/gzip",
    ]
    proc = subprocess.run(
        cmd,
        cwd=tarball.parent,
        check=True,
        capture_output=True,
        text=True,
    )
    info = json.loads(proc.stdout)
    digest = info.get("reference", "")
    if "@" in digest:
        return digest.split("@", 1)[1]
    return info.get("digest", "")


def oras_pull(ref: str, dest_dir: Path) -> Path:
    """Pull an OCI artifact reference into dest_dir and return the tarball path."""
    oras = require_oras()
    dest_dir.mkdir(parents=True, exist_ok=True)
    cmd = [oras, "pull", ref, "-o", str(dest_dir)]
    subprocess.run(cmd, check=True, capture_output=True, text=True)

    tarballs = sorted(dest_dir.glob("*.tar.gz"))
    if not tarballs:
        raise RuntimeError(f"No .tar.gz payload found after pulling {ref}")
    return tarballs[0]


def safe_extract_tarball(tarball: Path, dest_dir: Path) -> None:
    """Extract a .tar.gz safely, rejecting path traversal, links, and special files."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest_root = dest_dir.resolve()
    with tarfile.open(tarball, mode="r:gz") as tf:
        for member in tf.getmembers():
            if not (member.isfile() or member.isdir()):
                raise RuntimeError(f"Unsafe non-regular entry in tarball: {member.name}")
            member_path = (dest_root / member.name).resolve()
            if not str(member_path).startswith(str(dest_root) + os.sep) and member_path != dest_root:
                raise RuntimeError(f"Unsafe path in tarball: {member.name}")
        if sys.version_info >= (3, 12):
            tf.extractall(dest_root, filter="data")
        else:
            tf.extractall(dest_root)


def ensure_target_extracted(
    entry: dict,
    registry: str,
    cache_dir: Path,
    dest_dir: Path | None = None,
) -> Path:
    """Ensure a manifest target entry is cached locally and extracted.

    Returns the directory containing the extracted oracle files.
    """
    bundle_sha256 = entry["bundle_sha256"]
    cached_root = cache_dir / bundle_sha256
    extracted_dir = cached_root / "files"
    tarball_path = cached_root / "answers.tar.gz"

    if not extracted_dir.is_dir():
        cached_root.mkdir(parents=True, exist_ok=True)
        if not tarball_path.is_file():
            digest = entry.get("digest")
            ref = entry.get("ref") or (
                f"{registry}@{digest}" if digest else f"{registry}:sha256-{bundle_sha256}"
            )
            with tempfile.TemporaryDirectory(dir=cached_root) as tmp:
                pulled = oras_pull(ref, Path(tmp))
                shutil.move(str(pulled), str(tarball_path))

        actual_sha = sha256_file(tarball_path)
        if actual_sha != bundle_sha256:
            tarball_path.unlink(missing_ok=True)
            raise RuntimeError(
                f"Checksum mismatch for bundle: expected {bundle_sha256}, got {actual_sha}"
            )

        with tempfile.TemporaryDirectory(dir=cached_root) as tmp_extract:
            safe_extract_tarball(tarball_path, Path(tmp_extract))
            shutil.move(tmp_extract, str(extracted_dir))

    if dest_dir is not None:
        if dest_dir.exists():
            shutil.rmtree(dest_dir)
        shutil.copytree(extracted_dir, dest_dir)
        return dest_dir

    return extracted_dir


def cmd_hash_dir(args: argparse.Namespace) -> int:
    with tempfile.TemporaryDirectory() as tmp:
        tarball = Path(tmp) / "answers.tar.gz"
        bundle_sha, file_hashes = build_deterministic_bundle(
            Path(args.source), tarball, suffix=args.suffix
        )
    print(
        json.dumps(
            {
                "bundle_sha256": bundle_sha,
                "file_count": len(file_hashes),
                "files": file_hashes,
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


def cmd_pack(args: argparse.Namespace) -> int:
    manifest_path = Path(args.manifest)
    manifest = load_manifest(manifest_path)
    registry = args.registry or manifest.get("registry", DEFAULT_REGISTRY)
    manifest["registry"] = registry

    with tempfile.TemporaryDirectory() as tmp:
        tarball = Path(args.out) if args.out else Path(tmp) / "answers.tar.gz"
        bundle_sha, file_hashes = build_deterministic_bundle(
            Path(args.source), tarball, suffix=args.suffix
        )
        tag = f"sha256-{bundle_sha}"
        digest = ""
        if args.push:
            digest = oras_push(registry, tag, tarball)

        if args.cache:
            cache_root = Path(args.cache_dir) / bundle_sha
            cache_root.mkdir(parents=True, exist_ok=True)
            shutil.copy2(tarball, cache_root / "answers.tar.gz")
            extracted_dir = cache_root / "files"
            if extracted_dir.exists():
                shutil.rmtree(extracted_dir)
            safe_extract_tarball(cache_root / "answers.tar.gz", extracted_dir)

    existing_env = manifest["targets"].get(args.target, {}).get("env", {})
    env_meta: dict[str, str] = dict(existing_env) if isinstance(existing_env, dict) else {}
    if args.env_json:
        with Path(args.env_json).open("r", encoding="utf-8") as f:
            loaded = json.load(f)
        if not isinstance(loaded, dict):
            raise ValueError(f"--env-json must contain a JSON object: {args.env_json}")
        env_meta.update({str(k): str(v) for k, v in loaded.items()})
    for item in args.meta:
        if "=" not in item:
            raise ValueError(f"Invalid --meta value '{item}'; expected KEY=VALUE")
        key, val = item.split("=", 1)
        env_meta[key.strip()] = val.strip()

    entry: dict = {
        "bundle_sha256": bundle_sha,
        "ref": f"{registry}@{digest}" if digest else f"{registry}:{tag}",
    }
    if env_meta:
        entry["env"] = dict(sorted(env_meta.items()))
    entry["files"] = file_hashes
    if digest:
        entry["digest"] = digest

    manifest["targets"][args.target] = entry
    save_manifest(manifest_path, manifest)

    print(
        f"Updated target '{args.target}' ({len(file_hashes)} files, bundle sha256:{bundle_sha[:12]})"
    )
    if args.push:
        print(f"Pushed to {entry['ref']}")
    return 0


def cmd_pull(args: argparse.Namespace) -> int:
    manifest = load_manifest(Path(args.manifest))
    registry = args.registry or manifest.get("registry", DEFAULT_REGISTRY)
    cache_dir = Path(args.cache_dir)

    targets = [args.target] if args.target else sorted(manifest["targets"].keys())
    if not targets:
        print("No targets found in manifest.", file=sys.stderr)
        return 1

    for target in targets:
        if target not in manifest["targets"]:
            print(f"Error: target '{target}' not found in manifest.", file=sys.stderr)
            return 1
        entry = manifest["targets"][target]
        dest = None
        if args.dest:
            dest = Path(args.dest) if len(targets) == 1 else Path(args.dest) / target
        out_path = ensure_target_extracted(entry, registry, cache_dir, dest_dir=dest)
        print(f"{target}: {out_path}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Pack, push, pull, and cache SUNDIALS oracle answer bundles in ghcr.io."
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_hash = sub.add_parser("hash-dir", help="Compute deterministic bundle and file hashes")
    p_hash.add_argument("source", help="Directory containing oracle files")
    p_hash.add_argument("--suffix", default=".out", help="File suffix to include (default: .out)")
    p_hash.set_defaults(func=cmd_hash_dir)

    p_pack = sub.add_parser("pack", help="Pack a target directory and update the manifest")
    p_pack.add_argument("source", help="Directory containing oracle files for the target")
    p_pack.add_argument(
        "--target",
        required=True,
        help="Target key, e.g. linux-ubuntu24.04-x86_64/gcc/spack-v1.2.2/double",
    )
    p_pack.add_argument(
        "--meta",
        action="append",
        default=[],
        help="Environment metadata KEY=VALUE to store under target 'env' (repeatable)",
    )
    p_pack.add_argument(
        "--env-json",
        help="Path to a JSON object with environment metadata to merge into target 'env'",
    )
    p_pack.add_argument(
        "--manifest",
        default=str(DEFAULT_MANIFEST),
        help=f"Path to manifest JSON (default: {DEFAULT_MANIFEST})",
    )
    p_pack.add_argument("--registry", help=f"OCI registry repo (default: {DEFAULT_REGISTRY})")
    p_pack.add_argument("--out", help="Optional output path for the generated .tar.gz bundle")
    p_pack.add_argument("--suffix", default=".out", help="File suffix to include (default: .out)")
    p_pack.add_argument("--push", action="store_true", help="Push bundle to ghcr.io via oras")
    p_pack.add_argument(
        "--cache",
        action="store_true",
        help="Also store the packed bundle in the local cache directory",
    )
    p_pack.add_argument(
        "--cache-dir",
        default=str(default_cache_dir()),
        help="Local cache directory",
    )
    p_pack.set_defaults(func=cmd_pack)

    p_pull = sub.add_parser("pull", help="Pull and extract oracle bundles referenced by a manifest")
    p_pull.add_argument(
        "--manifest",
        default=str(DEFAULT_MANIFEST),
        help=f"Path to manifest JSON (default: {DEFAULT_MANIFEST})",
    )
    p_pull.add_argument("--target", help="Pull only a single target key")
    p_pull.add_argument("--dest", help="Optional destination directory to copy extracted files into")
    p_pull.add_argument("--registry", help=f"OCI registry repo (default: {DEFAULT_REGISTRY})")
    p_pull.add_argument(
        "--cache-dir",
        default=str(default_cache_dir()),
        help="Local cache directory",
    )
    p_pull.set_defaults(func=cmd_pull)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
