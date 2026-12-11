import argparse
import json
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from benchmarks.performance import compare

RUNNER = Path(__file__).with_name("compare.py")


def observations(ratios):
    return [
        {
            "order": "BA" if index % 2 else "AB",
            "baseline": {"seconds": 1.0, "check": "ok"},
            "candidate": {"seconds": ratio, "check": "ok"},
        }
        for index, ratio in enumerate(ratios)
    ]


class CompareTests(unittest.TestCase):
    def test_gate_is_inclusive_and_distinguishes_fail_from_inconclusive(self):
        for ratios, expected in (
            ([1.01] * 30, "pass"),
            ([1.02] * 30, "fail"),
            ([0.98] * 18 + [1.04] * 12, "inconclusive"),
        ):
            with self.subTest(expected=expected):
                report = compare.analyze(observations(ratios), 12, 1000)
                self.assertEqual(report["status"], expected)
                self.assertEqual(report["ci_ratio"], [min(ratios), max(ratios)])
                if expected == "inconclusive":
                    self.assertLess(report["median_ratio"], report["ratio_limit"])

    def test_bootstrap_preserves_pairs_and_seed(self):
        pairs = observations([0.99] * 30)
        for index, pair in enumerate(pairs):
            pair["baseline"]["seconds"] = 2.0**index
            pair["candidate"]["seconds"] *= 2.0**index
        report = compare.analyze(pairs, 87, 1000)
        self.assertEqual(report["ci_ratio"], [0.99, 0.99])

        varied = observations([1 + index / 1000 for index in range(30)])
        report = compare.analyze(varied, 87, 1000)
        self.assertEqual(report, compare.analyze(varied, 87, 1000))
        self.assertGreater(report["ci_ratio"][1], report["ci_ratio"][0])

    def test_invalid_pairs(self):
        with self.assertRaisesRegex(ValueError, "30 complete pairs"):
            compare.analyze(observations([1.0] * 29), 0, 1000)
        for measurement, message in (
            (None, "missing candidate"),
            ({"seconds": 1.0}, "check mismatch"),
            ({"seconds": 1.0, "check": "other"}, "check mismatch"),
            ({"seconds": 0}, "finite and positive"),
            ({"seconds": -1}, "finite and positive"),
            ({"seconds": float("nan")}, "finite and positive"),
            ({"seconds": float("inf")}, "finite and positive"),
        ):
            with self.subTest(measurement=measurement):
                pairs = observations([1.0] * 30)
                pairs[0]["candidate"] = measurement
                with self.assertRaisesRegex(ValueError, message):
                    compare.analyze(pairs, 0, 1000)

        pairs = observations([1.0] * 30)
        pairs[1]["order"] = "AB"
        with self.assertRaisesRegex(ValueError, "expected execution order BA"):
            compare.analyze(pairs, 0, 1000)

        pairs = observations([1.0] * 30)
        pairs[1]["baseline"]["check"] = pairs[1]["candidate"]["check"] = "changed"
        with self.assertRaisesRegex(ValueError, "check token changed between pairs"):
            compare.analyze(pairs, 0, 1000)

    def test_actual_invocation_order(self):
        with patch.object(compare, "measure") as measure:
            list(compare.collect_pairs(["baseline"], ["candidate"], 3))
        self.assertEqual(
            [call.args[0][0] for call in measure.call_args_list],
            ["baseline", "candidate", "candidate", "baseline", "baseline", "candidate"],
        )

    def test_shell_free_parsing(self):
        self.assertEqual(compare.command_argv("prog 'a b' ';'"), ["prog", "a b", ";"])
        self.assertEqual(compare.command_argv('["prog", "a b"]'), ["prog", "a b"])
        for value in ("", "[]", '["prog", 1]', "prog 'unclosed"):
            with self.subTest(value=value), self.assertRaises(argparse.ArgumentTypeError):
                compare.command_argv(value)

    def test_bad_command_output(self):
        for code, message in (
            ("print('seconds=1'); raise SystemExit(7)", "exit status 7"),
            ("print('seconds=1'); print('debug')", "expected one stdout line"),
            ("print('seconds=NaN')", "finite and positive"),
            ("print('seconds=0')", "finite and positive"),
        ):
            with self.subTest(code=code), self.assertRaisesRegex(ValueError, message):
                compare.measure([sys.executable, "-c", code])

    def run_cli(self, *args):
        return subprocess.run(
            [sys.executable, str(RUNNER), *args], capture_output=True, text=True, check=False
        )

    def test_command_smoke_and_archive_round_trip(self):
        baseline = [sys.executable, "-c", "print('seconds=1 check=ok')"]
        candidate = [sys.executable, "-c", "print('seconds=1.01 check=ok')"]
        result = self.run_cli(
            "--baseline",
            shlex.join(baseline),
            "--candidate",
            json.dumps(candidate),
            "--reps",
            "1000",
            "--seed",
            "12",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual(report["pair_count"], 30)
        self.assertEqual([pair["order"] for pair in report["pairs"]], ["AB", "BA"] * 15)
        self.assertEqual(report["pairs"][0]["candidate"], {"seconds": 1.01, "check": "ok"})
        self.assertEqual(report["source"]["baseline_argv"], baseline)

        with tempfile.TemporaryDirectory() as temp:
            archive = Path(temp) / "report.json"
            archive.write_text(result.stdout, encoding="utf-8")
            replay = self.run_cli("--archive", str(archive), "--reps", "1000", "--seed", "12")
            self.assertEqual(replay.returncode, 0, replay.stderr)
            replay_report = json.loads(replay.stdout)
            self.assertEqual(replay_report.pop("source"), {"archive": str(archive)})
            del report["source"]
            self.assertEqual(replay_report, report)

    def test_archive_nonpassing_exit_codes(self):
        with tempfile.TemporaryDirectory() as temp:
            archive = Path(temp) / "report.json"
            for ratios, status, exit_code in (
                ([1.02] * 30, "fail", 1),
                ([0.98] * 18 + [1.04] * 12, "inconclusive", 3),
            ):
                with self.subTest(status=status):
                    archive.write_text(
                        json.dumps({"pairs": observations(ratios)}), encoding="utf-8"
                    )
                    result = self.run_cli("--archive", str(archive))
                    self.assertEqual(result.returncode, exit_code, result.stderr)
                    self.assertEqual(json.loads(result.stdout)["status"], status)

    def test_short_live_run_is_rejected_before_invocation(self):
        result = self.run_cli(
            "--baseline", "nonexistent-a", "--candidate", "nonexistent-b", "--pairs", "29"
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn("30 complete pairs", result.stderr)


if __name__ == "__main__":
    unittest.main()
