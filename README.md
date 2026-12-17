# PC-90221 · A common stabilizer span below 0.3899

[Five-page proof](proof.pdf) · [Markdown source](submission/proof.md) · [Problem #2000](https://github.com/OpenRSI-Foundation/physics-commons/issues/2000) · [Output](check_output.txt)

**Partial result.** The asymptotic binary exponent of the smallest common stabilizer list for the whole symmetric qubit subspace is strictly less than 3899/10000. The exact limit is open. We use the interpolation and face cost of [Tang, Zhu, Bai and Wang, version 1](https://arxiv.org/abs/2612.26983v1) and change which bits are eligible for each face row. A second theorem rules out merely changing the arities with full-pool independent slots under the specified shuffle and expected-cost test. It gives no lower bound on stabilizer rank.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, 50% each, supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) performed literature searches, mathematics, implementation, verification and writing.

## Reproduce from this directory

Use Python 3.12 (tested on 3.12.3, Linux x86-64) with assertions enabled. The checks are offline after installing python-flint; no external data, sample seed, GPU or parallel workers are needed. In an isolated Python environment:

~~~sh
python -m pip install python-flint==0.9.0
python -B submission/check.py
python -B submission/barrier.py
python -B submission/controls.py
python -B submission/alternative.py
python -B submission/face.py
~~~

* The first program certifies the full density domain for Theorem 1. It evaluates the explicit one-sided second order envelope with Arb, subdividing adaptively. Only the search for positive dyadic trial parameters uses machine floats. The proof does not require these parameters to be optimal.
* The second verifies the integer constraints and interval inequalities on [13 profiles](submission/profiles.csv) for Theorem 2. The arities beyond 4000 are handled analytically. No numerical optimizer is needed.
* The third recomputes the comparison by relative entropy with 48-digit decimal arithmetic, checks three damaged profiles and makes two adverse changes to the upper certificate. Failure of that certificate on its own would not rule out a particular exponent.
* The fourth uses 144-bit first-order interval series in both diagonal directions, with the entropy replaced by its tangent at the center of each square. The larger of the two absolute directional derivatives bounds the gradient in the dual norm of the square. It uses an expanded seven-slot polynomial and independent enclosure logic, sharing the table, trial selector and Arb library. It is slower and optional.
* The last checks the 16 four-letter coordinates and path counts of [1, Appendix E] in the proof, with exact integer pairs modulo z² − z + 1. This is a cross-check of a cited result.

The first two scripts and the mathematical argument are the certificates. The files in [trace/](trace/) document development. The large asymptotic construction is not a list enumeration at practical sizes. [Work log](log.md). The PDF can be built with Pandoc, LaTeX and the included style file (command in the log).

Original text and data: CC BY 4.0. Original software: Apache-2.0. Third-party materials retain their own terms.
