# A triangular lattice theorem for one oscillator

[Proof PDF, eleven pages](proof.pdf) / [PC-90240 source question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2450) / [Research log and prior work](log.md) / [Outputs](check_output.txt)

**Extension of [the first version](https://github.com/DelicateNorman/pc-90240/tree/32215115316cac647bcadd757aa3b80c36f460c7)** for [#2490](https://github.com/OpenRSI-Foundation/physics-commons/issues/2490): [a global shape penalty](stability.md) with matching orders at both ends, and [near-optimal probe bounds in laboratory coordinates](probe.md). [Additional outputs](stability_output.txt) and [timestamped excerpts](trace/stability.jsonl).

At cell area 2π, the triangular lattice is the unique optimal shape for exact single-probe discrimination of an infinite displacement alphabet, up to rotations. Its minimum mean photon number lies strictly between 0.0068200468171998 and 0.0068200468171999. The input is also unique up to phase. Proposed **partial result** for review: this does not settle the problem for all real areas above π.

[Theorem](result.md) → [geometry](geometry.md) → [sections](section.md) → [regularity](regularity.md) → [finite certificate](finite.md) → [exact ground state](support.md) → [inner comparison](inner.md) → [outer comparison](outer.md) → [independent checks](audit.md).

## Reproduce

From this directory with Python 3.12.3 and python-flint 0.9.0, assertions enabled:

~~~text
python3 -B central.py witness.json
python3 -B cover.py
python3 -B translate.py
python3 -B schur.py
python3 -B controls.py
python3 -B stable.py
python3 -B recheck.py
python3 -B budgets.py
~~~

The first two are the primary checks. An exception means rejection or an inconclusive check, not a counterexample. The [integers](witness.json) specify the central trial and response; the format, norms, moments and interpretation are in [finite.md](finite.md). Outer trials are generated internally and all inequalities checked on the actual trial. No reliance on convergence of the numerical generating method. The remaining checks use the same physical normalization but independent formulas or negative controls. All share the underlying mathematical problem; software tests do not check the analytical proof itself.

Optional with NumPy 2.5.5 and SciPy 1.18.1: run **physical.py** for sign and convention diagnostics. The exploratory files **explore.py**, **sample.py** and **generate.py** are not used by the verifiers. Run the last only in a scratch copy: it writes a fresh witness and last digits can depend on linear algebra libraries. The PDF can be rebuilt with **render.py**, Pandoc and pdfLaTeX including newtx, sourcesanspro, titlesec and fancyhdr.

[Selected tool outputs](trace/actions.jsonl) and [public draft lines](trace/drafts.jsonl) are redacted, timestamped excerpts from the development, not a full transcript. Labels are reconstructed; times are UTC and output times can refer to a later poll.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each): supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) performed research, analysis, coding, verification and drafting. Original text and data CC BY 4.0; original code Apache-2.0. See [log](log.md) for attribution and adaptations.
