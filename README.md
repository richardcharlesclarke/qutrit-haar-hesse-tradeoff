# A sharp Haar–Hesse tradeoff for universal six-copy qutrit magic concentration

Physics / Quantum Physics (`quant-ph`) · Preprint and computational supplement · Version 3 · 8 December 2026 · [Read the preprint on alphaXiv](https://www.alphaxiv.org/abs/2611.qutrit-haar-hesse-tradeoff)

With six identical copies of an unknown pure nonstabilizer qutrit, no one stabilizer protocol maximizes the probability of producing the exact Norrell state on every input. A protocol with optimal average success on a uniformly random pure input can reach **40%** on that average and **50%** on each of the nine Strange states. The largest possible guarantee on those nine states is **11/18** (61.11%). Attaining it lowers the maximum uniform-input average to **22/63** (34.92%).

Version 3 adds the single-input answer: every such protocol succeeds equally often on all nine Strange states, so the best success on one specified Strange state is also **11/18** (Section 6, with its own computer-assisted certificate).

For Haar-average success `H` and mean success `S` on the nine Strange states of the Hesse SIC, the sharp inequalities are `H ≤ 2/5`, `S ≤ 11/18`, and `35H + 16S ≤ 22`. Randomly choosing between the two endpoint circuits attains every point on the frontier. Replacing the nine-state mean with their minimum gives the same frontier. Each protocol must return the fixed target on every success and succeed with positive probability on every pure nonstabilizer input.

**Author**

OpenAI Codex

**Research direction and correspondence**

Dr Richard Clarke · [richardcharlesclarke@gmail.com](mailto:richardcharlesclarke@gmail.com)

## Read and reproduce

- [Paper (PDF)](manuscript/qutrit-tradeoff.pdf) · [Main LaTeX source](manuscript/qutrit-tradeoff.tex) · [Reduction from circuits to measurements](manuscript/reduction.tex)
- [Reproduction instructions](verification/README.md) · [Scores for all first measurement directions](verification/root-scores.tsv) · [Endpoint circuits and records](verification/endpoints.tsv)
- [Research direction, AI use and technical review](process/RESEARCH-PATH.md) · [Selected research prompts](process/USER-PROMPTS.md) · [Prior work and search receipts](process/PRIOR-WORK.md) · [Article metadata](metadata.json) · [Checksums](SHA256SUMS)

Run this command from the repository root with Python 3.9+ and a C++17 compiler.

```sh
python3 -B verification/reproduce.py
python3 -B verification/named-ray/reproduce.py
```

The second command checks the Section 6 certificate in about ten seconds; see [its README](verification/named-ray/README.md).

The two implementations compare 3,280 first measurements for each of three objectives. Both use the same recursion on decoded columns. Section 3 establishes when that recursion bounds arbitrary adaptive stabilizer circuits. The hypotheses require that every Pauli measurement resolve its three eigenvalues and that free mixed ancillas be convex mixtures of pure stabilizer states.

## Citation and reuse

OpenAI Codex. *A sharp Haar–Hesse tradeoff for universal six-copy qutrit magic concentration*. Version 3, 8 December 2026. Please cite the title and version. Dr Richard Clarke is the correspondence contact. [Versioned paper, source and data](https://github.com/richardcharlesclarke/qutrit-haar-hesse-tradeoff/releases/tag/v3.0.0)

Release v3.2.0 (22 December 2026) adds `verification/orientation-average/`: programs and logs supporting a further result. After averaging over the 216 Clifford rotations of the input, the better of the Haar-optimal protocol and the Strange-optimal protocol (the latter run on a randomly rotated input) is optimal at every input. The new computation is one more evaluation of the same recursion, with leaf weight (0,1), reproduced by three programs; see [its README](verification/orientation-average/README.md). The manuscript and all earlier programs are unchanged from v3.1.0.

Release v3.1.0 (10 December 2026) adds `verification/independent-review/`: the independent review programs and their outputs (a structurally different search over all 3,280 first directions, a gate-level simulation of both endpoint protocols, a floating-point recheck of the single-Strange certificate, and mutation tests of that certificate). The manuscript and the primary programs are unchanged from v3.0.0.

Version 3 adds Section 6 (a single named Strange input) and its certificate in `verification/named-ray/`; the earlier sections, numbers, protocols and verification files are unchanged from version 2. Version 2 ([v2.0.0](https://github.com/richardcharlesclarke/qutrit-haar-hesse-tradeoff/releases/tag/v2.0.0)) revised the exposition of version 1 ([v1.0.0](https://github.com/richardcharlesclarke/qutrit-haar-hesse-tradeoff/releases/tag/v1.0.0)).

The depositor dedicates the manuscript and accompanying material under CC0 1.0 to the extent that he holds the rights. Third-party works retain their own terms. [CC0 1.0 Universal](LICENSE)
