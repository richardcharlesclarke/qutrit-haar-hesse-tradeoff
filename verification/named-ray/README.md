# Named-ray certificate

This folder certifies the finite step behind the named-ray result. No exact productive rank-3 stabilizer code on six qutrits gives the named Strange ray a higher probability than its nine-ray mean. That is, no such code has 9 p(s) > Σ_{a,b} p(s_ab). The certificate covers every completion of every starting space of balanced checks.

## Inputs from the paper

- **Branch reduction on the full space.** This is the Lemma 4 argument, run on the 729-dimensional input space before any collective measurement. Every accepting history refines to branches K with K†K = cP. Here P projects onto a rank-3 stabilizer code, and K is a Clifford decoder to the Norrell state on that code. Exactness forces dim P·Sym⁶ ≤ 1, and each of the 12 single-qutrit stabilizer sixth powers must be annihilated.
- **Theorem 1.** The nine-ray mean satisfies S ≤ 11/18.

The certificate rules out a branch that favours the named ray. Summing over branches, and precomposing with collective displacements, makes all nine probabilities equal. Theorem 1 then bounds the named ray by 11/18.

## Running

From the repository root, with Python 3, NumPy and a C++17 compiler named `c++`:

```sh
python3 -B verification/named-ray/reproduce.py
```

The script builds everything in a temporary directory. It compares every printed line with `expected-output.txt` and exits non-zero on any difference. This covers the tuple and class counts, the seed ranks, the positive control, and both per-rank count lines. A filter that silently emptied would therefore fail.

It also runs an **at-mean control**. The script patches a temporary copy of `check-leaves.cpp` in two places. The above-mean filter uses `>=` in place of `>`, and codes that commute with the whole collective group are no longer skipped. The script requires that some leaves survive every test, including the Norrell test. It also requires every survivor to satisfy 9·val = sum exactly. This shows that the pipeline does reach exact Norrell leaves, and that each one sits exactly at the mean.

## Expected output

```
rank 3 ... after_gram_tests 189648 after_norrell_test 0
rank 4 ... after_gram_tests 31536 after_norrell_test 0
at_mean: rank 3 ... after_norrell_test 63648
at_mean: rank 4 ... after_norrell_test 20592
PASS: all count lines match; 84240 at-mean survivors, each with 9*val == sum
```

The at-mean survivors have named weight 54 (80,880 leaves) or 162 (3,360 leaves). The full output is in `expected-output.txt`. The whole run takes about 10 seconds on an Apple-silicon laptop, of which the certificate takes about 6 seconds.

## Files

- `tuples.cpp` enumerates ordered pairwise-orthogonal quadruples of balanced vectors and reduces them to 1,976 classes.
- `prepare.py` converts each class into independent checks and the characters it allows.
- `check-leaves.cpp` completes each starting space and applies the exact mean, Gram and Norrell tests modulo 65,521. It also runs the published positive control.
- `reproduce.py` is the driver. It runs the comparison and the at-mean control.

## Independent check

A separate private review re-implemented the certificate. That implementation used floating point and random probes in place of modular arithmetic. All 1,973 seeds matched. The review found the certificate sound. Its one robustness point, that the counts were never compared, is fixed by `reproduce.py` here. The C++ and NumPy sources are byte-identical to those reviewed.
