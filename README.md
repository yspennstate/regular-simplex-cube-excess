# Regular simplices in the cube and regular Hadamard matrices

[Paper (PDF)](main.pdf)

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem.

Zenodo: https://doi.org/10.5281/zenodo.24804857

Paper: `main.tex`, `main.pdf`. Check script: `code/check_norm.py`.

Let H be a Hadamard matrix of order N = n+1 whose first column is all ones. Removing that column from the rows of H
gives the vertices of a regular simplex S_H in the cube [-1,1]^n.

The paper proves that N times the norm of the linear interpolation projector at the vertices of S_H equals the
largest excess of a matrix obtained from H by changing the signs of rows and columns. Combined with Best's bound on
the excess, this shows that Nevskii's bound sqrt(n+1) is attained in dimension n if and only if a regular Hadamard
matrix of order n+1 exists. Such dimensions have the form 4u^2 - 1.

Nevskii's estimates on the ball already show that n+1 must be a square. The new parts of the paper are the identity
and the criterion.

`python3 code/check_norm.py` uses only the standard library and exact rational arithmetic. It does two things:

- recomputes the norms and switching excesses in the table of Section 4;
- checks the block construction of Proposition 3.2(i) for q = 2 and 4.

It runs in about five seconds (Mac mini, Python 3.9).

`CREDITS.md` lists the results of others that the paper uses.
