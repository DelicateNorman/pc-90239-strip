# PC-90239 | Quantitative ordering of magnetic rectangles

[Question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2388) · [Proof PDF](proof.pdf) · [Proof source and references](submission/proof.md) · [Outputs](check_output.txt) · [Work log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions, 50% each for guidance and computational resources. Research, proof, checks, code and writing with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** On the area-one rectangle with sides $e^t,e^{-t}$, subtract the field $B$ from the magnetic Dirichlet ground energy and divide by the zero-field ground energy. For every sufficiently large $B$ even this normalized quantity is strictly increasing for $t\ge0$. Over $[u,v]$ its log increment is strictly greater than

$$
\frac{2}{\pi^2}\int_u^v B e^{-2s}\tanh(2s)\,ds,
$$

with optimal coefficient. There is also a uniform upper estimate by a constant times the integral. We determine the leading shifted energy in the simultaneous large-aspect and large-effective-field limit, including the transition from a localized center to the strip. See Theorems 1–2 on page one. This extends [our earlier square comparison and fixed-shape asymptotics](https://github.com/OpenRSI-Foundation/physics-commons/issues/2663). No explicit onset for the ordering and no all-field solution are claimed.

## Reproducibility

The proof is analytic. No official checker. The following optional diagnostics use Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0. Run at the repository root, without Python optimization:

~~~sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/check.py
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/sharp.py
~~~

Expect successful exits and the [reported tables](check_output.txt) up to numerical rounding. The first program compares two separations of the torsion series, the even oscillator boundary equation, the kernel identity and two discretizations of the transition norm. The second checks normalized slopes by two methods and estimates thin-rectangle differences directly. These finite checks cannot certify the uniform estimates or determine the threshold. The case $B=40$ tests only the thin endpoint.

Build the PDF with Pandoc and LaTeX (including newtx and sourcesanspro):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Selected UTC session events](trace/actions.jsonl) include working drafts, technical tests, unsuccessful attempts and output excerpts. Descriptions are edited and outputs abridged; private context, local paths and unrelated work are omitted. Empty output means no retained text. The drafts are intermediate; the linked proof and scripts above are the final versions.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
