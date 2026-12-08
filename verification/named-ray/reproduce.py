"""Build and run the named-ray certificate and compare every printed line with expected-output.txt.

Two runs of the branch checker are made:
  1. check-leaves.cpp as shipped: no exact productive branch favours the named ray.
  2. an at-mean control, patched textually in a temporary directory: the above-mean
     filter uses >= instead of >, and codes commuting with the whole collective
     group are no longer skipped. Exact Norrell leaves must then survive every
     test, and each survivor must sit exactly at its nine-ray mean.
"""
from pathlib import Path
import re
import subprocess
import sys
import time
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
EXPECTED = ROOT / "expected-output.txt"

PATCHES = [
    ("  if (coll.size() > 1)\n    return; // commutes with the entire collective group, no advantage available\n",
     "  // at-mean control: codes commuting with the collective group are inspected too\n"),
    ("      if (9 * vals[0][l] > s)\n",
     "      if (9 * vals[0][l] >= s)\n"),
]


def compile_cpp(source, executable):
    subprocess.run(["c++", "-O3", "-std=c++17", str(source), "-o", str(executable)], check=True)


def run(cmd, expect_code=0, **kw):
    result = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if result.returncode != expect_code:
        sys.stderr.write(result.stdout + result.stderr)
        sys.exit(f"FAIL: {Path(cmd[0]).name} exited {result.returncode}, expected {expect_code}")
    return result


def main():
    start = time.monotonic()
    lines = []
    with TemporaryDirectory() as temp:
        scratch = Path(temp)
        source = (ROOT / "check-leaves.cpp").read_text()
        patched = source
        for old, new in PATCHES:
            if patched.count(old) != 1:
                sys.exit(f"FAIL: patch target not found exactly once: {old.strip()!r}")
            patched = patched.replace(old, new)
        (scratch / "check-leaves-at-mean.cpp").write_text(patched)

        compile_cpp(ROOT / "tuples.cpp", scratch / "tuples")
        compile_cpp(ROOT / "check-leaves.cpp", scratch / "check-leaves")
        compile_cpp(scratch / "check-leaves-at-mean.cpp", scratch / "check-leaves-at-mean")

        tuples = scratch / "tuples.txt"
        seeds = scratch / "seeds.txt"
        result = run([str(scratch / "tuples")])
        tuples.write_text(result.stdout)
        lines += result.stderr.splitlines()
        lines += run([sys.executable, "-B", str(ROOT / "prepare.py"), str(tuples), str(seeds)]).stdout.splitlines()
        lines += run([str(scratch / "check-leaves"), str(seeds)]).stdout.splitlines()
        main_done = time.monotonic()

        # The control is expected to exit 1: its after_norrell_test counts are nonzero.
        control = run([str(scratch / "check-leaves-at-mean"), str(seeds)], expect_code=1).stdout.splitlines()
        lines += ["at_mean: " + line for line in control]

    for line in lines:
        print(line)

    failures = []
    expected = EXPECTED.read_text().splitlines()
    if lines != expected:
        failures.append("output differs from expected-output.txt")
        for i in range(max(len(lines), len(expected))):
            got = lines[i] if i < len(lines) else "<missing>"
            want = expected[i] if i < len(expected) else "<missing>"
            if got != want:
                failures.append(f"  line {i + 1}: got {got!r}, expected {want!r}")

    # Semantic checks on the at-mean control, independent of the expected file.
    survivors = 0
    for line in control:
        m = re.fullmatch(r"rank [34] .* after_norrell_test (\d+)", line)
        if m:
            survivors += int(m.group(1))
    ratio_total = 0
    for line in control:
        m = re.fullmatch(r"(\d+),(\d+) (\d+)", line)
        if m:
            val, total, count = map(int, m.groups())
            ratio_total += count
            if 9 * val != total:
                failures.append(f"at-mean survivor not at the mean: 9*{val} != {total}")
    if survivors <= 0:
        failures.append("at-mean control: no leaf survived all tests")
    if ratio_total != survivors:
        failures.append(f"at-mean control: ratio lines cover {ratio_total} of {survivors} survivors")

    elapsed = time.monotonic() - start
    print(f"timing: certificate {main_done - start:.0f} s, total {elapsed:.0f} s", file=sys.stderr)
    if failures:
        sys.exit("FAIL:\n" + "\n".join(failures))
    print(f"PASS: all count lines match; {survivors} at-mean survivors, each with 9*val == sum")


if __name__ == "__main__":
    main()
