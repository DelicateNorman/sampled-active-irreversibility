# What is lost between two position samples?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

[Question and proof](proof.pdf) · [Text](proof.md) · [Development notes](log.md) · [Selected actions](actions.jsonl)

We compare the position-only relative entropy rates for continuous and discrete observation of a trapped run-and-tumble particle. We derive a formula for the weak-noise coefficient at each fixed relative bin length and prove strict increase for integer coarsening. Is the coefficient strictly increasing between arbitrary positive bin lengths?

## Reproduction

Run from this directory. Tested with Python 3.12.3, python-flint 0.9.0 and mpmath 1.3.0.

~~~sh
python3 -m pip install python-flint mpmath scipy numpy
sh run.sh
~~~

Compare with [output.txt](output.txt). The rate bounds in the proof use no numerical inputs.

* [verify.py](verify.py) uses 160-bit real ball arithmetic and monotone integration. The integer pairs in [bounds.json](bounds.json) enclose the comparison integral in Section 6 in units of 0.001. The keys are logarithms of the inverse noise variance. Fifteen altered bound pairs are tested for rejection.
* [audit.py](audit.py) independently calculates the absolute moments by rational integration, compares the log growth of the total likelihood with the formula from the geometric mean at ten parameter values, and checks the one-flip bridge calculation. The quadratures are diagnostics using 56 decimal digits of working precision.

To rebuild the paper, use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

Text and data under CC BY 4.0. Code under Apache-2.0.

## Nested grids

[nested.py](nested.py) is a numerical diagnostic for Section 11. Run it with one OpenBLAS thread. It uses the monotone dependence on the normal increment to compute the transition probabilities by bisection on a finite grid, sends overflows to the two extreme cells and normalizes stationary weights by the integral of the correction in Section 7. For two adjacent fine bins the one-flip conditional integral is the sum of two terms in the code, depending on which bin contains the flip. Integrating its log against two independent normal increments and subtracting from the coarse log gives the gap.

The two calculations use different upper cutoffs, mesh widths and Gaussian orders. [Reference values](nested.txt) are approximate. Neither rounding nor discretization nor tail error is certified. This program cannot decide the nonnested question.
