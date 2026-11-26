# Reproducing the six-copy qutrit tradeoff

Run the following command from this directory (or supply the path to the script). It requires Python 3.9 or newer and a C++17 compiler named `c++`. It builds in a temporary directory and uses only the two standard libraries. The default uses three search processes. Pass `--jobs 1` for serial execution.

```sh
python3 -B reproduce.py
```

## What is checked

1. Reconstruct the 81 rows of the second implementation's three input columns from the degree-six physical input monomials. Starting with the Norrell ray, check exact projective closure under the Pauli shift, clock, Fourier and quadratic phase generators and equality with all 36 target rays.
2. Construct each endpoint directly from the six physical coordinate labels for both canonical sector frequencies. Each accepted branch gives three output polynomials over the Eisenstein integers. Check proportionality to a fixed correctable Norrell ray as polynomial identities. Identify accepted records with pure V and pure W amplitude and check that neither vanishes identically. The paper's coverage argument uses these two tests. Evaluate each accepted polynomial on the Strange state with its actual normalization, integrate its squared modulus against Haar measure via exact simplex moments, and compare all accepted records with `endpoints.tsv`.
3. Compile both Bellman implementations and run them with the three objectives below. For each projective root direction, the maximum accounts for all three root outcomes and all allowed subsequent measurements conditioned on those outcomes. Check all 9,840 pairs (3,280 roots times three objectives) across the two codebases and against `root-scores.tsv`. Check their diagonal/nondiagonal counts in `histograms.tsv`.

| Command-line objective | Integer leaf weights on the two columns | Maximum | Number of maximizing roots |
|---|---:|---:|---:|
| haar | (3,2) | 2268 | 15 |
| strange | (1,0) | 396 | 30 |
| joint | (7,2) | 3564 | 30 |

The conditional root direction is the eight-trit string of shift components followed by clock components in physical coordinate order. The first nonzero trit is one. A cyclic permutation of the six identical inputs identifies the implementations' pivot sites. The different orders of the clock and shift operators induce only an outcome relabeling within each direction. The three maxima are separate single-objective evaluations. The two explicit circuits certify joint attainability at their respective endpoints.

## Normalization and reduction

A branch with f Fourier-direction measurements omits f factors of 1/√3 in its stored columns. Multiplying the integer score at a diagonal step by three makes the final score equal to 27 times the sum of squared, normalized accepted column norms. Their two scores are v,w. For one canonical tree used in all sectors, H=(3v+2w)/5670 and S=v/648. If the eight sectors use different trees, substitute the mean sector scores. Thus the joint bound is 35H+16S=(7v+2w)/162≤22. Across the full recursion each raw coefficient is a sum of at most 27 roots of unity. Even a crude combined bound of 27 leaves, 27 normalization factor, three rows and nine total leaf weight gives an integer score below 15 million. Signed 32-bit or wider arithmetic suffices in the primary search. The second implementation uses 64-bit Eisenstein coefficients.

The finite checks certify the search class and the two constructed circuits. The manuscript supplies the argument from arbitrary operational stabilizer circuits to sector-first experiments and then to these adaptive trees. The one-state optimum over unrestricted circuits is a separate objective.

## Source files

- `column_search.cpp` uses the first preprint's main column recursion. It uses little-endian coordinates, a first nonzero pivot and a support index for the forbidden stabilizer column.
- `projector_search.cpp` adapts the first preprint reviewer's independently written search. It uses big-endian coordinates, a last nonzero pivot, a full forbidden column, and an explicit 36-ray table. Its input files are `columns.txt` and `rays.txt`. The checker `input_tables.py` independently regenerates the columns and verifies the orbit.
- `endpoints.py` implements both fixed trees. Running it alone prints the full accepted records. In `endpoints.tsv`, two(s,o,e) means that coordinate o is ωᵉ times coordinate s and the third coordinate vanishes. Three(s,o,l,e,f) gives relative coordinates 1,ωᵉ,−2ωᶠ at s,o,l. Thus the output correction is known before the input is supplied.

OpenAI Codex adapted the code for the two-ensemble objectives. The original second implementation and its input tables were produced by Claude Opus 5.5 during the preceding preprint's private technical review. The two searches share the analytic measurement-tree reduction. [First preprint and original code release](https://github.com/richardcharlesclarke/six-copy-qutrit-concentration/releases/tag/v1.0.0)
