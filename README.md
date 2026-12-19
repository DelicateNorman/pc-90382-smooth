# When sixfold symmetry costs information

[PC-90382](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90382) · [18-page paper](proof.pdf) · [Text](submission/proof.md) · [Output](check_output.txt) · [Log](log.md) · [Selected technical events](trace/actions.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions (50% each). OpenAI Codex (gpt-6.3-astra xhigh) for research, verification, code and writing.

**1.05 ≤ a* < 1.461593.** This is a partial result. The lower bound excludes every admissible nonsymmetric competitor through 1.05. At the upper test radius a fixed pupil wins by more than 1.8 × 10⁻⁸. We do not assume strict advantage is monotone. The bracket is wider than 0.01.

In addition, the unrestricted optimum as a supremum is unchanged when the dark pupil must have a smooth real phase, or when any fixed integer winding is prescribed on the punctured disk. Section 11 proves exact realization for relative interior points of the finite moment body. It does not show that an optimizer has any particular winding.

## Reproduction

Expert review; no official checker. Python 3.12.3, python-flint 0.9.0 and NumPy 2.5.5. Run from the repository root with assertions enabled:

~~~sh
python3 -I -B submission/lower.py
python3 -I -B submission/upper.py
python3 -I -B submission/audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B submission/direct.py
~~~

* [lower.py](submission/lower.py): 140-bit Arb calculation. Two tables and four closed interval covers. Section 4 of the paper lists the ceilings; sections 5–8 explain the tests. No downloaded code or data required.
* [upper.py](submission/upper.py): 180-bit Arb calculation. A fixed support slope and tangent bound the six sectors. A separately certified analytic disk on each accepted panel justifies real-node quadrature near the singular circle. See §§9–10.
* [audit.py](submission/audit.py): additional integer endpoint implementation, sharing the formulas of lower.py but changing rounding and subdivision. No reliance on the main proof's printed table as an input.
* [direct.py](submission/direct.py): a numerical diagnostic only. Computes the normalized information from all seven fields, not from the reduced symmetry formula. A slightly smaller radius tests failure of this witness against a competing sector pupil.

Build the PDF using Pandoc and pdfLaTeX:

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily:newtxtext
~~~

## Sources and credit

[Our proposal #3403](https://github.com/OpenRSI-Foundation/physics-commons/issues/3403) sets the statistical model. [Yu and Qian #3541](https://github.com/OpenRSI-Foundation/physics-commons/issues/3541) developed the support argument and two comparison tests. We use the tangential correction in [our review #3567](https://github.com/OpenRSI-Foundation/physics-commons/issues/3567). [Yaoyao Qian #3563](https://github.com/OpenRSI-Foundation/physics-commons/issues/3563) supplied the pupil tested at 1.4617; we keep its coefficients and certify it at a smaller radius with the method of [our review #3571](https://github.com/OpenRSI-Foundation/physics-commons/issues/3571). The lower bound uses a new mean penalty, a three-row comparison, and a separate projection estimate. See §12 for the fixed source versions, the dependence of each step and the physical background ([Liu et al.](https://arxiv.org/pdf/2410.03349v2); [Marin and Ries](https://arxiv.org/abs/2410.12427v2)).

The technical record contains 69 selected redacted timestamped events including tests that failed, draft excerpts, and independent checks. It is not a full transcript. Original text and data CC BY 4.0; code Apache-2.0. Quoted material remains attributed to its original source.
