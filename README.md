# Sign patterns with one negative entry outside the diagonal

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.07628](https://hexagonmath.org/2612.07628).

A square matrix A can describe a system of quantities that push each other up or down. The matrix exp(tA) then
says how the state at time t depends on the state at the start. If all entries of exp(tA) are positive, every
push up at the start is felt everywhere as a push up at time t.

Suppose that we know only the signs of the numbers in A and not their size. When can we be sure that all entries
of exp(tA) are positive for all large t? One says that the sign pattern *requires eventual exponential positivity*.

If there is no negative entry outside the diagonal, the answer is old: this holds if and only if the pattern cannot
be split into parts (it is irreducible). A theorem of E. M. Ellison, L. Hogben and M. J. Tsatsomeros from 2010 [1]
says that there are no other patterns with this property. This needs an additional assumption: the paper before this
one [2] has the example

    0  +  -
    0  0  +
    +  0  0

and asks for all patterns. The paper in this repository, [paper.tex](paper.tex), answers this for the patterns with
exactly one negative entry outside the diagonal, for every number of rows, and for all patterns with four or five
rows.

## The theorem

Let the negative entry be in row s and column t. Draw a point for every row number and an arrow from i to j for every
positive entry in row i and column j, where i and j are different. Call a point *bound* if its diagonal entry is
negative, and *free* otherwise. The points other than s and t are the inner points.

The pattern requires eventual exponential positivity if and only if

- (A) along the arrows one gets from every point to every other one, there is an arrow from t to s, and it is the only
  arrow that starts in t and the only one that ends in s;
- (B) the diagonal entries of s and t are not positive;
- (C) some inner point is free;
- (D) a condition on nested paths of bound points: a path of bound points from s to t may have at most two of
  them, a detour of bound points that leaves this path and comes back to it may have at most two points, a detour
  from the detour, too, and so on.

The first three conditions were known to be necessary [2]. Condition (D) matters only for six or more rows. If one of
the conditions fails and the pattern is irreducible, there is a matrix with these signs for which exp(tA) has negative
entries again and again.

## An example that you can check

The matrix

    A =   0   1  -4
          0  -1   1
          1   0   0

violates (C): the only inner point is number 2, and its diagonal entry is negative. The eigenvalues of A are the
zeros of z^3 + z^2 + 4z + 3. One of them is -0.7832. There is no other real one, because the slope 3z^2 + 2z + 4 is
always positive. The sum of the zeros is -1. So the other two have the real part -0.108. They are not real, and they
lie to the right of the real one. So for large t the entries of exp(tA) swing between plus and minus.

With a free inner point, that is with 0 or a positive number in place of the -1, this cannot happen, however large the
number 4 is made.

## How many patterns

| rows | negative entries outside the diagonal | patterns that require eventual exponential positivity |
| --- | --- | --- |
| 3 | 1 | 48 |
| 3 | 2 | 12 (from [2]) |
| 4 | 1 | 6912 |
| 4 | 2 | 864 |
| 5 | 1 | 3340480 |
| 5 | 2 | 148320 |

Patterns with four or five rows and more than two negative entries outside the diagonal never have the property.
[orders45.json](orders45.json) has the patterns with four and five rows, without their diagonals and up to
renumbering.

## Check it

    python3 verify.py

This needs Python 3.8 or later, no other packages and less than a minute. The last line has to be CONFIRMED. For a
matrix of whole numbers the program finds out exactly, without rounding, whether the eigenvalue on the far right is
real and has positive eigenvectors. That decides the question. It checks the numbers in the table and the matrices in
the paper, it tests random matrices for patterns that satisfy the conditions, and for patterns that violate them it
follows the proofs, builds a matrix and shows that it fails. For four and five rows and at least two negative entries
it does this for every pattern that passes the first conditions.

    python3 second_check.py

This also takes less than a minute. It shares no code with the first program. It counts the patterns in another way and
computes exp(tA) itself for t up to 2^40, with lower and upper bounds for every entry. Both programs run on GitHub
after every change. [matrices.json](matrices.json) has matrices that fail.

The programs only cover small patterns and samples. That the statements hold in general rests on the proofs, which do
not use them.

## Open questions

- Which patterns with two or more negative entries outside the diagonal have the property? The paper has an answer if the
  pairs of opposite signs lie far enough apart. The first open cases have six rows.
- If an irreducible pattern guarantees that exp(tA) has no negative entries for large t, are all entries then positive for
  large t? This is true if there is only one negative entry outside the diagonal.

How the work was made is stated in the Acknowledgments of the paper.

1. E. M. Ellison, L. Hogben and M. J. Tsatsomeros, [Sign patterns that require eventual positivity or require
   eventual nonnegativity](https://doi.org/10.13001/1081-3810.1350), *Electronic Journal of Linear Algebra* 19
   (2010), 98-107, Theorem 2.9.
2. D. Ireland, A conjecture of Erickson on sign patterns that require eventual exponential nonnegativity, 2026.
   <!-- first paper: add the link here -->

The paper has the full list of references.

## License and citation

Programs and data: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
