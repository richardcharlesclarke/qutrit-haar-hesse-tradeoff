# Independent review programs

These programs were written and run by Anthropic Claude Opus 5.5 in review sessions, separately from the primary programs in `verification/` (written by OpenAI Codex). They cross-check the frontier, the two endpoint protocols and the single-Strange certificate. They were added in release v3.1.0 (10 December 2026). Before that they were held privately, and the version 3 manuscript describes only part of them; see "Relation to the version 3 manuscript" below. The manuscript and the primary programs are unchanged.

Every program here was rerun on 10 December 2026 before deposit, except `indep.py`, which takes about two hours. The reruns matched the stored outputs.

## `stabtree/`: a structurally different search over all 3,280 first directions

`stabtree.cpp` evaluates the three weighted support values (Haar `(3,2)`, Strange `(1,0)`, joint `(7,2)`) for each first measurement direction. It does not use the decode maps or the ray table of the primary programs. It works with stabilizer groups and exact eigenprojections in the 81-dimensional decoded sector, enumerates later measurements as the centralizer of the current group modulo the group, and uses a frame-free leaf test.

It shares two things with the primary programs:
- the input columns (`../columns.txt`);
- the reduction to trees of three logical measurements.

```bash
c++ -O2 -std=c++17 -o stabtree stabtree.cpp
cut -f1 ../root-scores.tsv | tail -n +2 | ./stabtree ../columns.txt > scores.tsv
```

**Output.** Each line is one direction with its three scores. The full run takes several hours on one core, so it was split into chunks. The stored outputs are:
- `scores-first-74.tsv`: the first 74 directions checked;
- `scores-remaining-3206.tsv`: the other 3,206.

`python3 compare_scores.py` checks all 3,280 against `../root-scores.tsv`: 0 mismatches (`compare_scores.log`).

## `endpoint-sim/`: gate-level simulation of protocols A and B

`endpoint_sim.py` (NumPy) builds each accepted record of both endpoint protocols as an explicit 3 × 729 operator on six qutrits, in every collective sector. It shares no code with `../endpoints.py`. It checks:
- that each accepted record is exact on the symmetric subspace;
- that the records form a valid instrument;
- the Haar averages `H_A = 2/5` and `H_B = 22/63`;
- the success `1/2` (A) and `11/18` (B) on all nine Strange states of the Hesse SIC.

It also checks that no rejected record is exact with positive weight. As a comparison, it runs Prakash's known-input two-copy filter.

`coverage_check.py` confirms that records 001 and 010 of B carry pure `W_k` and pure `V_k`. Both logs are included.

```bash
python3 endpoint_sim.py      # about 10 s
python3 coverage_check.py
```

## `named-ray-recheck/`: floating-point recheck of the single-Strange certificate

`indep.py` (NumPy) re-enumerates the completions of all 1,973 starting classes. It uses its own linear algebra, its own Weyl tables and random probe vectors in place of the certificate's fixed probes, in floating point. It reproduces the certificate's counts class by class:
- above mean 2,190,960 and 728,584;
- after the Gram test 189,648 and 31,536;
- after the Norrell test 0 and 0.

It shares only the starting classes (`seeds.txt`) with `../named-ray/`. Regenerate them there with `tuples.cpp` and `prepare.py`, as in `../named-ray/reproduce.py`. The regenerated file is byte-identical to the one used here.

```bash
python3 indep.py seeds.txt indep-all.out    # about two hours on several cores
```

## `mutation-tests/`: the certificate's tests are not vacuous

`check-mut.cpp` is `../named-ray/check-leaves.cpp` with command-line flags that switch individual tests off or alter them; the default flags reproduce the original. `run-mutants.sh` runs all 22 mutants (`m-*.out`). The path to the seeds file is now an argument; that is the only change to the script.

The positive control passes in every run. Survivors of all tests (rank-3 plus rank-4 starting classes):

- **`nonorrell` (no Norrell test):** 189,648 + 31,536 = 221,184 above-mean pairs survive.
- **`nogram` (no Gram tests):** 205,392 + 200,246 = 405,638 above-mean pairs survive.
- **`ge nocoll matchA`** (`≥` in place of `>`, commuting codes not skipped):
  - 63,648 + 20,592 = 84,240 at-mean pairs pass both tests.
  - These include 126 copies, up to permutation of the six inputs, of the accepted record 001 of protocol A.
- **Still no survivors:** the other variants of the comparison or skip (`ge`, `nocoll`), one Gram test alone (`gram1`, `gram2`), the deliberately wrong arithmetic (`badconj`, `tinL`, `strangeY`, `negshift`), and changes of cube root, logical Weyl or prime (`altroot`, `tidx=*`, `p=*`).
- **Many survivors**, as expected: the combined relaxations `3d` and `5j`.

The Norrell test is necessary but not sufficient for a Norrell output. In the review, a sample of at-mean survivors included some with outputs in the Strange orbit; that sampling script is not included.

## Relation to the version 3 manuscript

- **Third program, root count.** The version 3 manuscript says the structurally different third program had checked 74 of the 3,280 first directions. The full run since then covers all 3,280, with no mismatches.
- **Independent recheck.** The `named-ray/` README calls the floating-point recheck "a separate private review". It is the program in `named-ray-recheck/`.
