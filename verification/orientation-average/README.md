# Orientation-averaged optimum: verification

Added in release v3.2.0 (22 December 2026). The manuscript in `manuscript/` and all earlier verification files are unchanged.

## The result these programs support

Average the success probability of an exact six-copy stabilizer protocol over the 216 single-qutrit Clifford rotations of its input. At every pure input this average is at most

    max{ (3/5) v + (4/5) w ,  (11/15) v + (22/45) w },

where `v` and `w` are two Clifford-invariant sextic functions of the input. The first term is the success of the Haar-optimal protocol A. The second is the success of the Strange-optimal protocol B after a uniformly random Clifford rotation of the input. Protocol B itself is not rotation invariant, and on about 4% of Haar-random inputs it does better than this bound. The bound applies to orientation averages, not to each input separately.

The proof is analytic except for three evaluations of this repository's tree recursion. Two are already in the paper: leaf weights (1,0) and (7,2). The new one has leaf weight (0,1); its maximum root score is 648, which gives the bound y ≤ 4/5. The proof appears as Theorem 7 (Section V.E) of the merged manuscript in preparation for journal submission.

## Files

| File | What it does | Written by |
|---|---|---|
| `check_orientation_average.py` | Main check. Part 1 takes about 10 s and needs NumPy. Part 2 (`--search`) adds the objective `wonly` (leaf weight (0,1)) to copies of `../column_search.cpp` and `../projector_search.cpp`, compiles and runs them, and checks that the maximum is 648 and that both programs give the same multiset of the 3,280 root scores. | Claude Opus 5.5 |
| `codes_independent.cpp` | Search written from scratch. It enumerates all 298,480 two-dimensional isotropic subspaces of F₃⁸ with their stabilizer codes and characters, and evaluates leaves from the characteristic functions of the modes, without the column recursion. It prints maxima for nine weight directions. | Claude Opus 5.5, separate review session |
| `reviewer_independent_check.py` | The adversarial reviewer's own implementation: explicit Pauli eigenprojectors and its own Norrell test. With `--six` it also builds random non-covariant protocols and checks that their 216-rotation averages obey the bound. One line that wrote an unused cache file has been removed. | Claude Opus 5.5, adversarial review session |
| `check.log`, `codes.log`, `reviewer.log` | Outputs of the runs below, 22 December 2026. | — |

## Running

From the repository root. Requires Python 3.9+ with NumPy, and a C++17 compiler named `c++`.

```sh
python3 -I verification/orientation-average/check_orientation_average.py --search
python3 -I verification/orientation-average/reviewer_independent_check.py --six
c++ -O2 -std=c++17 -pthread -o /tmp/codes verification/orientation-average/codes_independent.cpp && /tmp/codes
```

The first command checks the following:

- **Group and projectors.** The 216-element Clifford group and its action on Sym⁶(C³). The mode projectors P_v and P_w have rank 8 each, are orthogonal, are complementary to the span of the stabilizer sixth powers, and commute with all 216 Cliffords. The commutant on their sum has dimension 2.
- **Endpoint protocols.** Both are rebuilt from their measurement trees, with an exactness test against the 36 target rays. The checks are p_A = (3/5)v + (4/5)w, p_B(s) = 11/18, and that the 216-rotation average of p_B equals (11/15)v + (22/45)w.
- **Pentagon.** Its vertices are computed exactly from the three support values.
- **Searches (part 2).** The search results described above.

All comparisons use absolute tolerances.

## Status

No human specialist has checked the proof or the programs, and none of the programs has been formally verified.
