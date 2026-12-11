import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from benchmarks.performance import signals

RUNNER = Path(__file__).with_name("signals.py")
SASS = """\
Fatbin elf code:
================
arch = sm_80
        Function : kernel
        /*0000*/    @!P0 BRA 0x20;      /* 0x0000000000008947 */
                                        /* 0x000fea0003800000 */
        /*0010*/    FADD R1, R2, R3;    /* 0x0000000302017221 */
        /*0020*/    EXIT;              /* 0x000000000000794d */
"""
AMDGPU = """\
/tmp/base.hsaco:\tfile format elf64-amdgpu

Disassembly of section .text:

0000000000001000 <kernel>:
    s_cbranch_execz 1         // 000000001000: BF880001
    v_add_f32_e32 v1, v2, v3   // 000000001004: 06020702
0000000000001008 <target>:
    s_endpgm                  // 000000001008: BF810000
"""
PERF_ROW = "10000;;instructions:u;4935051;100.00;;\n"


class ISATests(unittest.TestCase):
    def test_sass_preserves_predicates_operands_addresses_and_encoding(self):
        baseline = signals.parse_isa(SASS, "cuda")
        for old, new in (
            ("@!P0", "@P0"),
            ("R2, R3", "R3, R2"),
            ("BRA 0x20", "BRA 0x10"),
            ("/*0020*/", "/*0030*/"),
            ("0x000fea0003800000", "0x000fea0003800001"),
        ):
            with self.subTest(old=old):
                self.assertNotEqual(baseline, signals.parse_isa(SASS.replace(old, new), "cuda"))

    def test_amdgpu_ignores_filename_but_preserves_labels_and_control_flow(self):
        baseline = signals.parse_isa(AMDGPU, "amdgpu")
        self.assertEqual(
            baseline, signals.parse_isa(AMDGPU.replace("/tmp/base.hsaco", "test.hsaco"), "amdgpu")
        )
        for old, new in (
            ("<target>", "<new_target>"),
            ("s_cbranch_execz 1", "s_cbranch_execz 2"),
            ("v2, v3", "v2, -v3"),
        ):
            with self.subTest(old=old):
                changed = AMDGPU.replace(old, new)
                self.assertNotEqual(baseline, signals.parse_isa(changed, "amdgpu"))

    def test_invalid_disassembly(self):
        for backend, text in (
            ("cuda", "\n \n"),
            ("cuda", "Function : missing\n/* 0x1234 */"),
            ("cuda", "/*0010*/ /* 0x1234 */"),
            ("amdgpu", "Object has no executable sections"),
            ("amdgpu", ".long 0xffffffff // 000000000000: FFFFFFFF"),
            ("amdgpu", SASS),
            ("amdgpu", AMDGPU + "llvm-objdump: error: partial dump\n"),
        ):
            with self.subTest(backend=backend, text=text), self.assertRaises(ValueError):
                signals.parse_isa(text, backend)

    def test_live_disassembly_commands_and_errors(self):
        for backend, tool, text in (
            ("cuda", ["cuobjdump", "--dump-sass"], SASS),
            ("amdgpu", ["llvm-objdump", "-d", "-z", "-r"], AMDGPU),
        ):
            with self.subTest(backend=backend), patch.object(signals.subprocess, "run") as run:
                run.return_value = subprocess.CompletedProcess([], 0, text, "")
                self.assertEqual(
                    signals.read_isa("-binary", backend, False), signals.parse_isa(text, backend)
                )
                self.assertEqual(run.call_args.args[0], [*tool, os.path.abspath("-binary")])
                for status, stdout, stderr in (
                    (1, text, "failed"),
                    (0, text, "warning"),
                    (0, "", ""),
                ):
                    run.return_value = subprocess.CompletedProcess([], status, stdout, stderr)
                    with self.assertRaises(ValueError):
                        signals.read_isa("binary", backend, False)

    def test_prepared_cli_exit_codes(self):
        with tempfile.TemporaryDirectory() as directory:
            baseline = Path(directory) / "base.sass"
            candidate = Path(directory) / "candidate.sass"
            baseline.write_text(SASS, encoding="utf-8")
            paths = [baseline, candidate]
            for text, exit_code, status in (
                (SASS + "\n", 0, "no_change"),
                (SASS.replace("@!P0", "@P0"), 1, "trigger_timing"),
                ("", 2, None),
            ):
                with self.subTest(exit_code=exit_code):
                    candidate.write_text(text, encoding="utf-8")
                    result = subprocess.run(
                        [sys.executable, str(RUNNER), "isa", "cuda", "--prepared", *paths],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(result.returncode, exit_code, result.stderr)
                    if status:
                        self.assertEqual(json.loads(result.stdout)["status"], status)
                    else:
                        self.assertIn("invalid candidate", result.stderr)


class PerfTests(unittest.TestCase):
    def test_perf_requires_a_positive_fully_scheduled_count(self):
        self.assertEqual(signals.parse_perf(PERF_ROW), 10000)
        for text in (
            "",
            PERF_ROW * 2,
            PERF_ROW.replace("instructions:u", "instructions"),
            PERF_ROW.replace("10000", "<not supported>"),
            PERF_ROW.replace("10000", "<not counted>"),
            PERF_ROW.replace("10000", "10,000"),
            PERF_ROW.replace("10000", "0"),
            PERF_ROW.replace("4935051", "0"),
            PERF_ROW.replace("100.00", ""),
            PERF_ROW.replace("100.00", "99.99"),
        ):
            with self.subTest(text=text), self.assertRaises(ValueError):
                signals.parse_perf(text)

    def test_perf_uses_separate_counter_output_and_shell_free_args(self):
        def fake_perf(argv, **kwargs):
            (fd,) = kwargs["pass_fds"]
            self.assertEqual(
                argv,
                [
                    "perf",
                    "stat",
                    "-x",
                    ";",
                    "--no-big-num",
                    "-e",
                    "instructions:u",
                    "--log-fd",
                    str(fd),
                    "--",
                    "bench",
                    "a b",
                    ";",
                ],
            )
            self.assertFalse(kwargs.get("shell", False))
            self.assertEqual(kwargs["env"]["LC_ALL"], "C")
            os.write(fd, PERF_ROW.encode("ascii"))
            return subprocess.CompletedProcess(argv, 0, "", "99999;;instructions:u;1;100.00")

        with (
            patch.object(signals.sys, "platform", "linux"),
            patch.object(signals.subprocess, "run", side_effect=fake_perf) as run,
        ):
            self.assertEqual(signals.measure_instructions(["bench", "a b", ";"]), 10000)
            run.side_effect = None
            run.return_value = subprocess.CompletedProcess([], 1, "", "Permission denied")
            with self.assertRaisesRegex(ValueError, "Permission denied"):
                signals.measure_instructions(["bench"])

    def test_cpu_cli_threshold_scope_and_invalid_exit(self):
        for candidate, exit_code, status in (
            (9999, 0, "no_trigger"),
            (10100, 0, "no_trigger"),
            (10101, 1, "trigger_timing"),
            (ValueError("counter unavailable"), 2, None),
        ):
            stdout, stderr = io.StringIO(), io.StringIO()
            with (
                self.subTest(candidate=candidate),
                patch.object(
                    signals, "measure_instructions", side_effect=[10000, candidate]
                ) as measure,
                contextlib.redirect_stdout(stdout),
                contextlib.redirect_stderr(stderr),
            ):
                code = signals.main(
                    ["cpu", "--baseline", "bench 'a b'", "--candidate", '["bench", ";"]']
                )
            self.assertEqual(code, exit_code)
            self.assertEqual(
                [call.args[0] for call in measure.call_args_list],
                [["bench", "a b"], ["bench", ";"]],
            )
            if status:
                report = json.loads(stdout.getvalue())
                self.assertEqual(report["status"], status)
                self.assertEqual(report["candidate_instructions"], candidate)
                self.assertIn("whole-process", report["scope"])
            else:
                self.assertIn("invalid candidate: counter unavailable", stderr.getvalue())


if __name__ == "__main__":
    unittest.main()
