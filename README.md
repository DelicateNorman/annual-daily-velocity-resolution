# Dark matter velocity resolution

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

Read the [16-page note](proof.pdf) or its [source](proof.md). Theorems 1 and 2 are analytic. The first gives matching orders of magnitude for the joint limit. The second identifies a sequence of auxiliary maxima that would have to share its leading constant.

## Candidate test

Run with standard Python 3.12.

~~~sh
python3 -B cone.py example.json
~~~

The JSON object has a positive integer m and lists named even and odd. Each list gives one polynomial in three variables as rows [i,j,k,c], meaning $c X^iY^jZ^k$. Exponents are nonnegative integers, the coefficient is a nonzero integer and each exponent triple can occur only once per polynomial. An empty list denotes zero. At least one polynomial must be nonzero. Clear rational denominators by multiplying both polynomials by the same positive integer.

Section 12 explains how any such pair determines a signed velocity distribution from a smooth bump of total mass one on a cube. The checker verifies the precise cone divisibilities (9) by long division in Z. A normal exit certifies the weighted projection constraints (2) for that family. A rejected order does not exclude lower orders. For the provided example, order two passes and order three fails. The program does not certify a transport cost or decide the joint limit.

## Independent tests

~~~sh
python3 -B direct.py
python3 -B audit.py
~~~

The first uses exact fractions. Before the normalization of $G$ in Section 8, write $M$ for the integral of the original product on the cube. For horizontal boosts $(x,y,0)$ the signed integral of squared relative speed to power $2m$ equals
$$
                    M (2m)!(1-x^2-y^2)^m
$$
by moving the wave operator onto the power of a linear function. The preceding power gives zero. The program tests both predictions by expanding the differentiated polynomial first and integrating monomials directly. It uses nine orders and three rational boosts.

The second uses NumPy 2.6.0 and SymPy 1.14.0. It exercises the checker with changed coefficients and orders, checks derivatives on a parametrized cone, directly differentiates weighted speed powers and compares sphere quadrature with a tridiagonal eigenvalue. Its geometry test checks both radial intervals of Section 2. The last two tests use ordinary floating point. The combined output of the three commands is [output.txt](output.txt).

## Illustration and build

Run **figure.py** with NumPy and Matplotlib 3.11.2 to regenerate the [sections](sections.png). Run **sh rebuild.sh** with Pandoc, TeX Live, latexmk and Poppler to build the note. The temporary directory is build/.

The [research record](log.md) and [technical excerpts](actions.jsonl) describe the development and checks.
