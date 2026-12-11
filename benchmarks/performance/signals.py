"""Screen for ISA changes or retired-instruction growth before dedicated timing."""

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if __package__:
    from .compare import command_argv
else:
    from compare import command_argv

ISA_TOOLS = {"cuda": ("cuobjdump", "--dump-sass"), "amdgpu": ("llvm-objdump", "-d", "-z", "-r")}
ISA_INSTRUCTION = {
    "cuda": re.compile(r"^/\*[0-9a-fA-F]+\*/\s*\{?\s*(?:@!?\w+\s+)?[A-Z]\w*[^;]*;"),
    "amdgpu": re.compile(r"^[a-zA-Z]\w*.*?\s*//\s*[0-9a-fA-F]+:\s+[0-9a-fA-F]{8}\b"),
}
OBJDUMP_HEADER = re.compile(r".+:\s+file format (\S+)")
DIAGNOSTIC = re.compile(
    r"^(?:cuobjdump\b|llvm-objdump\b|(?:fatal|error|warning)\s*:)", re.IGNORECASE
)
PERF_EVENT = "instructions:u"
PERF_SEPARATOR = ";"


def parse_isa(text, backend):
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    # Keep layout, labels, encodings, and operands. Only strip the input filename.
    if backend == "amdgpu" and lines and (header := OBJDUMP_HEADER.fullmatch(lines[0])):
        lines[0] = f"file format {header[1]}"
    if "\0" in text or "\x1b" in text or any(DIAGNOSTIC.match(line) for line in lines):
        raise ValueError(f"invalid {backend} disassembly (diagnostic or non-text output)")
    if not any(ISA_INSTRUCTION[backend].match(line) for line in lines):
        raise ValueError(f"no {backend} instructions found in disassembly")
    return lines


def read_isa(path, backend, prepared):
    if prepared:
        return parse_isa(Path(path).read_text(encoding="utf-8"), backend)

    tool = ISA_TOOLS[backend]
    result = subprocess.run(
        [*tool, os.path.abspath(path)],
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    if result.returncode or result.stderr.strip():
        raise ValueError(f"{tool[0]} (exit {result.returncode}): {result.stderr.strip()}")
    return parse_isa(result.stdout, backend)


def parse_perf(text):
    rows = [line.split(PERF_SEPARATOR) for line in text.splitlines() if line.strip()]
    if len(rows) != 1 or len(rows[0]) < 5:
        raise ValueError(f"expected exactly one perf stat row for {PERF_EVENT}")
    count, unit, event, runtime, running = (field.strip() for field in rows[0][:5])
    if unit or event != PERF_EVENT:
        raise ValueError(f"expected an unambiguous perf stat count for {PERF_EVENT}")
    if not re.fullmatch(r"[0-9]+", count) or int(count) <= 0:
        raise ValueError(f"{PERF_EVENT} count unavailable or not positive: {count!r}")
    if (
        not re.fullmatch(r"[0-9]+", runtime)
        or int(runtime) <= 0
        or not re.fullmatch(r"100(?:\.0+)?", running)
    ):
        raise ValueError(f"{PERF_EVENT} not fully scheduled (perf reports {running!r}%)")
    return int(count)


def measure_instructions(argv):
    if sys.platform != "linux":
        raise ValueError("retired-instruction measurement requires Linux perf stat")
    # Benchmark stdout/stderr must not be mistaken for the counter record.
    with tempfile.TemporaryFile(mode="w+", encoding="utf-8") as stats:
        fd = stats.fileno()
        result = subprocess.run(
            [
                "perf",
                "stat",
                "-x",
                PERF_SEPARATOR,
                "--no-big-num",
                "-e",
                PERF_EVENT,
                "--log-fd",
                str(fd),
                "--",
                *argv,
            ],
            pass_fds=(fd,),
            stdin=subprocess.DEVNULL,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            env={**os.environ, "LC_ALL": "C"},
            check=False,
        )
        if result.returncode:
            raise ValueError(f"perf stat (exit {result.returncode}): {result.stderr.strip()}")
        stats.seek(0)
        return parse_perf(stats.read())


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Exit codes: 0 no timing trigger, 1 trigger dedicated timing, 2 invalid.",
    )
    modes = parser.add_subparsers(dest="signal", required=True)
    isa = modes.add_parser(
        "isa",
        help="compare GPU disassembly",
        description="Compare CUDA binaries or already-extracted AMDGPU code objects.",
        epilog=(
            "For --prepared, capture successful stdout from 'cuobjdump --dump-sass FILE' "
            "or 'llvm-objdump -d -z -r FILE' (use the same tool version and target for both)."
        ),
    )
    isa.add_argument("backend", choices=ISA_TOOLS)
    isa.add_argument("baseline")
    isa.add_argument("candidate")
    isa.add_argument("--prepared", action="store_true", help="inputs are disassembly text files")
    cpu = modes.add_parser(
        "cpu",
        help="compare Linux perf retired user-space instructions",
        description=(
            "Measure whole-process user-space instructions (including startup and inherited "
            "tasks, not just the kernel under test). An increase >1% triggers dedicated timing."
        ),
    )
    for side in ("baseline", "candidate"):
        cpu.add_argument(
            f"--{side}", required=True, type=command_argv, help="quoted command or JSON argv"
        )
    args = parser.parse_args(argv)

    values = {}
    for side in ("baseline", "candidate"):
        try:
            source = getattr(args, side)
            if args.signal == "isa":
                values[side] = read_isa(source, args.backend, args.prepared)
            else:
                values[side] = measure_instructions(source)
        except (OSError, ValueError) as exc:
            print(f"{parser.prog}: invalid {side}: {exc}", file=sys.stderr)
            return 2

    report = {"signal": args.signal}
    if args.signal == "isa":
        trigger = values["candidate"] != values["baseline"]
        report.update(backend=args.backend, status="trigger_timing" if trigger else "no_change")
    else:
        trigger = 100 * values["candidate"] > 101 * values["baseline"]
        report.update(
            event=PERF_EVENT,
            scope="whole-process user-space instructions, including inherited tasks",
            baseline_instructions=values["baseline"],
            candidate_instructions=values["candidate"],
            status="trigger_timing" if trigger else "no_trigger",
        )
    print(json.dumps(report, indent=2))
    return int(trigger)


if __name__ == "__main__":
    sys.exit(main())
