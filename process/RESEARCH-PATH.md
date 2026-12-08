# Research direction, AI use and technical review

The preceding study established a six-copy threshold for exact qutrit magic concentration and a sharp Haar-average yield of 2/5. It left open whether one protocol could be best on every input. Dr Richard Clarke asked for a comparison of this question with other possible projects, chose the qutrit tradeoff, and specifically commissioned an adversarial examination of the step from the measurement search to arbitrary circuits. He is the research director and correspondence contact. [Preceding preprint](https://www.alphaxiv.org/abs/2611.six-copy-qutrit-magic-concentration)

## Development

OpenAI Codex developed the proof, identified the second endpoint circuit, searched for related results, wrote the manuscript and adapted the verification programs for the two input ensembles. For each allowed circuit it considered two quantities, the Haar-average success and the mean success on the nine Strange states. The two extremal protocols, the sharp supporting inequality and classical mixtures of protocols yield the frontier. Any protocol that dominated on every input would have to attain both separate maxima at once, which the supporting inequality excludes. [Paper](../manuscript/qutrit-tradeoff.pdf) · [Literature search](PRIOR-WORK.md)

## What the technical model review checked

Anthropic Claude Opus 5.5 audited the reduction by tracing possible circuit histories, including ancillary systems introduced mid-circuit, conditioned corrections, discards and early acceptance. It reported that the reduction covers those histories within the stated operational model. It also simulated both endpoint circuits in the full 729-dimensional input space and recovered their success probabilities across the nine-state ensemble.

Claude reran the two supplied programs, which agree on all 9,840 direction–objective pairs. The programs share the same recursion. One descends from Codex's code for the earlier paper, and one adapts Claude's code from its review of that paper. A third program written by Claude for this review used a stabilizer-group search with a different test for exact output. It agreed on all 74 starting directions it checked, comprising all 40 diagonal and 34 nondiagonal choices. The complete first-measurement set contains 3,280 directions. [Verification instructions, code origins and checked tables](../verification/README.md)

Following the review, the public manuscript makes the allowed ancillas and measurements explicit in Lemma 4 and describes the shared recursion and code origins beside the computational certificate. The proof and computations are available for examination and reproduction.

## Version 2 editorial revision (1 December 2026)

Version 2 changes the exposition only. No theorem, assumption, number, protocol or computational certificate changed, and the verification files are identical to version 1. Anthropic Claude Fable 5.2 revised the connecting prose and checked the revised text against the version 1 statements: the operational question now comes first, the figure is read in the text, the proof of the reduction carries step labels, and colliding symbols were renamed. OpenAI Codex made the final edits. It is now named as author, the Section 4 frame reduction cites parity rather than complex conjugation, and the open question about a single named Strange state is restated. [Paper](../manuscript/qutrit-tradeoff.pdf) · [Version 1 release](https://github.com/richardcharlesclarke/qutrit-haar-hesse-tradeoff/releases/tag/v1.0.0)
