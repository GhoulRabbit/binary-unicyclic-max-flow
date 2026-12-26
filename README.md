# Quantum max-flow on binary unicyclic networks with shared tensors

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 26 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

We determine quantum max-flow for trivalent binary trees and unicyclic networks with arbitrary shared tensors, local index orders and boundary cuts. A local cofactor formula gives the inverse of the alternating flattening in optimal generic bond dimension four.

The paper builds on prior cycle results by Gesmundo, Landsberg and Walter and by [Zhang](https://doi.org/10.5281/zenodo.24537650). It treats arbitrary sharing and slot orders, including the [nonalternating](https://doi.org/10.5281/zenodo.24545872) case, as well as trees attached to the cycle.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

Run `python check.py` with Python 3.10 or later to reproduce [the finite checks](checks.txt). The script uses the standard library. The general claims are proved in the paper.

## Problem and version links

[Cui, Freedman, Sattath, Stong and Minton, the equality question after Definition 4.1](https://arxiv.org/pdf/1508.04644#page=10) · [Paper page](https://ghoulrabbit.github.io/binary-unicyclic-max-flow/) · [Version 1.0](https://github.com/GhoulRabbit/binary-unicyclic-max-flow/tree/v1.0) · [Citation](CITATION.cff)

When do quantum max-flow and quantum min-cut agree for binary tensor networks with shared tensors and arbitrary local index orders? Every tree and every odd unicyclic network in the trivalent binary model attains its cut. On an alternating cycle the flow is three quarters of the cut exactly when each unordered pair of colored tensor slots occurs equally on odd and even edges. Trees attached to a cycle yield a block formula with a sharp bound on the deficit. For arbitrary site tensors the alternating determinant is a power of the difference of two local determinant products. The inverse has periodic bond dimension at most four, generically four from eight sites on.

在二元三价网络中，任意树和奇单圈图都达到最小割。对于交替偶圈，逐一比较带颜色的张量槽位对在奇偶边上的出现次数。每对次数都相等时，最大流恰为最小割的四分之三，其余情形达到最小割。带树的单圈图有精确分块公式。交替展平可逆时，其逆张量的键维至多为四，八站点起一般情形恰好需要四。

Zirun Nie. Quantum max-flow on binary unicyclic networks with shared tensors. Preprint, version 1.0, 26 December 2026. https://github.com/GhoulRabbit/binary-unicyclic-max-flow/tree/v1.0
