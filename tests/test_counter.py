import collections
import os
from pathlib import Path
import random
import struct
import subprocess
import tempfile
import unittest


PROGRAM = Path(__file__).resolve().parents[1] / "protein-kmer"
GROUPS = {
    residue: str(group)
    for group, residues in enumerate(
        ("AVLIM", "FWY", "STNQ", "KRH", "DE", "G", "P", "C")
    )
    for residue in residues
}


def reference(records, k):
    counts = collections.Counter()
    for record in records:
        window = ""
        for residue in record.upper():
            if residue not in GROUPS:
                window = ""
                continue
            window = (window + GROUPS[residue])[-k:]
            if len(window) == k:
                counts[window] += 1
    return counts


class CounterTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.input = self.root / "input.fa"
        self.output = self.root / "counts.pkmer"
        self.env = os.environ.copy()
        self.env["TMPDIR"] = str(self.root)

    def run_program(self, *args, success=True, env=None):
        result = subprocess.run(
            [str(PROGRAM), *map(str, args)],
            text=True,
            capture_output=True,
            env=env or self.env,
        )
        if success:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def count(self, k, budget=65536):
        return self.run_program(
            "count", "-k", k, "-m", budget, "-o", self.output, self.input
        )

    def dump(self):
        output = self.run_program("dump", self.output).stdout
        return {
            key: int(count)
            for key, count in (line.split("\t") for line in output.splitlines())
        }

    def assert_no_spills(self):
        self.assertEqual(list(self.root.glob("protein-kmer-*")), [])
        self.assertEqual(list(self.root.glob("*.tmp.*")), [])

    def test_grouping_boundaries_and_multiline_fasta(self):
        records = ["MAFDMAFD", "acdefghiklmnpqrstvwy", "AM", "FD", "AAxAA"]
        self.input.write_text(
            ">first\nMAFD\nMAFD\n>all\r\nacdefghiklmnpqrstvwy\r\n"
            ">third\nAM\n>fourth\nFD\n>fifth\nAAxAA\n>empty\n"
        )
        self.count(2)
        self.assertEqual(self.dump(), reference(records, 2))
        self.assert_no_spills()

    def test_forced_spills_match_reference_and_in_memory(self):
        randomizer = random.Random(351)
        alphabet = "ACDEFGHIKLMNPQRSTVWYBX*-"
        records = [
            "".join(randomizer.choice(alphabet) for _ in range(2500))
            for _ in range(3)
        ]
        self.input.write_text("".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(records)))
        self.count(4, 256)
        spilled_bytes = self.output.read_bytes()
        self.assertEqual(self.dump(), reference(records, 4))
        self.assert_no_spills()
        self.count(4, 65536)
        self.assertEqual(self.output.read_bytes(), spilled_bytes)
        self.assert_no_spills()

    def test_extreme_k_values_and_empty_results(self):
        self.input.write_text(">a\nACDEFGHIKLMNPQRSTVWYACDE\n>b\nA\n")
        for k in (1, 21):
            with self.subTest(k=k):
                self.count(k, 256)
                self.assertEqual(self.dump(), reference(["ACDEFGHIKLMNPQRSTVWYACDE", "A"], k))
        self.input.write_text(">a\nAA\n")
        self.count(21)
        self.assertEqual(self.dump(), {})

    def test_bad_arguments_and_fasta(self):
        self.input.write_text(">ok\nACD\n")
        for k in ("0", "22", "-1", "abc"):
            result = self.run_program(
                "count", "-k", k, "-o", self.output, self.input, success=False
            )
            self.assertIn("k-mer length", result.stderr)
        self.run_program("count", "-k", 2, "-m", 1, "-o", self.output,
                         self.input, success=False)
        for contents in ("ACD\n", ">\nACD\n", ">a\nAC.D\n", ""):
            self.input.write_text(contents)
            self.count_bad_fasta()

    def count_bad_fasta(self):
        result = self.run_program(
            "count", "-k", 2, "-o", self.output, self.input, success=False
        )
        self.assertIn("FASTA", result.stderr)
        self.assert_no_spills()

    def test_cleanup_after_error_and_output_preserved(self):
        self.output.write_bytes(b"existing output")
        self.input.write_text(">a\n" + "ACDEFGHIKLMNPQRSTVWY" * 10 + ".\n")
        result = self.run_program(
            "count", "-k", 3, "-m", 256, "-o", self.output, self.input,
            success=False,
        )
        self.assertIn("invalid FASTA character", result.stderr)
        self.assertEqual(self.output.read_bytes(), b"existing output")
        self.assert_no_spills()

    def test_missing_temp_directory_and_same_input_output(self):
        self.input.write_text(">a\n" + "ACDEFGHIKLMNPQRSTVWY" * 3 + "\n")
        original = self.input.read_bytes()
        result = self.run_program(
            "count", "-k", 3, "-o", self.input, self.input, success=False
        )
        self.assertIn("same file", result.stderr)
        self.assertEqual(self.input.read_bytes(), original)
        bad_env = self.env.copy()
        bad_env["TMPDIR"] = str(self.root / "missing")
        result = self.run_program(
            "count", "-k", 3, "-m", 256, "-o", self.output, self.input,
            success=False, env=bad_env,
        )
        self.assertIn("temporary directory", result.stderr)
        self.assertFalse(self.output.exists())

    def test_cleanup_when_output_cannot_be_created(self):
        self.input.write_text(">a\n" + "ACDEFGHIKLMNPQRSTVWY" * 10 + "\n")
        result = self.run_program(
            "count", "-k", 3, "-m", 256, "-o", self.root / "missing" / "out",
            self.input, success=False,
        )
        self.assertIn("cannot create output", result.stderr)
        self.assert_no_spills()

    def test_binary_format_and_corruption(self):
        self.input.write_text(">a\nMAFDMAFD\n")
        self.count(2)
        data = self.output.read_bytes()
        self.assertEqual(data[:10], b"PKMER\r\n\x00\x01\x02")
        self.assertEqual(
            [struct.unpack("<QQ", data[i:i + 16]) for i in range(32, len(data), 16)],
            [(0, 2), (1, 2), (12, 2), (32, 1)],
        )
        for damaged in (data[:31], data[:-1], data[:32] + bytes(16)):
            self.output.write_bytes(damaged)
            self.run_program("dump", self.output, success=False)


if __name__ == "__main__":
    unittest.main()
