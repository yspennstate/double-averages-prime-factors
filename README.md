# Divergence of double ergodic averages along the number of prime factors

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167903.svg)](https://doi.org/10.5281/zenodo.25167903)

Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25167903

## Abstract

Let Ω(n) be the number of prime factors of n counted with multiplicity. Bergelson and Richter proved that in a uniquely ergodic system the averages of a continuous function along T^{Ω(n)}x converge at every point x. Charamaras, Koutsogiannis and Tsinas asked under which assumptions the double averages of F(T^{Ω(n)}x) G(T^{2Ω(n)}x) converge for all continuous F, G and every point x. We show that convergence of averages along Ω(n) of a bounded sequence implies convergence of its Cesàro averages, with the same limit. Combined with an example of Ouyang and Wu, this gives a minimal uniquely ergodic homeomorphism for which the double averages diverge at some point. We also give a homeomorphism all of whose positive powers are uniquely ergodic, and a point at which the double averages have both 1 and −1 as limit points.

## Files

- `double-averages-prime-factors.tex`, [`double-averages-prime-factors.pdf`](double-averages-prime-factors.pdf): the paper.
- `check_divergence.py`: checks with Python 3 and its standard library. For the example of Theorem 1.3 it verifies exactly the phase boundaries and their gaps, the signs on the intervals I_j, and the Cesàro averages at K = a_j and K = 3a_j/2 against their closed forms; it prints the averages along Ω(n) for N a power of two from 2^10 to 2^20, and checks the Poisson-geometric mixture identity used in the proof of Theorem 1.1 by numerical integration in floating point.
- `CHECK.log`: the output of `python3 check_divergence.py`.

No computation is needed for the proofs.
