# Independent checks

These are alternatives or cross-checks, not assumptions in the proof above.

## Translation instead of a Laguerre recurrence

**translate.py** uses the polynomial model $|n\rangle\leftrightarrow Z^n/\sqrt{n!}$ with $a=\partial_Z$, $a^\dagger=Z$. Moving the raising exponential to the other side of the inner product in normal ordering gives
$$
 \langle g,W_z f\rangle
 = e^{-|z|^2/2}\sum_{k\ge0} k!\,
 \overline{[Z^k]\,g(Z+\bar z)}\,[Z^k]\,f(Z-\bar z).
$$
For polynomials this is a finite sum. The code uses real parts, pairs the displaced vectors by **differences** of indices, and acts by derivatives to compute $H,L_1$. It recomputes the center, its response and the density sums at 768 bits. For the latter, sum square shells $\max(|p_1|,|p_2|)=l$ through $19$ (inversion and swapping coordinates conserve magnitudes); bound the tail as before with $8l$ instead of $6l$ and first omitted shell 20. The two calculations agree, including a residual variance between $3.18175$ and $3.18176$ times $10^{-17}$.

## An outer argument without a second eigenvalue estimate

In **schur.py** use only the nearest six coefficients, replacing $.3$ by $.32$ in the slope and keeping the intercept $.173$. The norm is below $1.04$ throughout $r\le .518$. Matrix entries now come from differentiating the generating function in the first variable; from row zero we use
$$
 \sqrt{i+1}\,M_{i+1,j}=zM_{ij}+\sqrt j\,M_{i,j-1}.
$$
Take 29 geometric radii from $.0095$ to $.518$ inclusive and eleven equal angular subdivisions of the same sector. Use the tangent at the arithmetic midpoint in polar coordinates. Here $A_s$ denotes the operator with this changed potential. For a vertex let $t$ denote the required tangent height, $K=A_s-t$, and take a trial $u$ of vacuum coefficient one, through number 56, using the approximate elimination procedure above.

On even vectors perpendicular to the vacuum, $K\ge b=5(1-r)-1.04-t>0$ by the form bound for $L$. Write any even vector as $cu+y$, $y$ perpendicular to the vacuum. Completing the square proves positivity if
$$
 \langle u,Ku\rangle-
 \frac{\|Ku\|^2-|\langle0|Ku\rangle|^2}{b}>0 .
$$
The subtraction in the numerator removes the vacuum component, which cannot pair with $y$. Compute full norms by $W_pW_q=W_{p+q}$ on the fixed lattice. The 308 quadrilaterals all pass, including the odd tests. The minimum margin in this last display exceeds $5.44\cdot10^{-6}$.

For the short-vector check, **controls.py** uses $d=.24$, 135 intervals of length $.02$ and rational arithmetic. On each interval maximize $x^n\exp(-x)$ at $n$ clipped to the interval. For negative exponential arguments Taylor degrees 29 and 38 give lower and upper bounds by the signed remainder. Bound all $n\ge36$ by $2d^2 6^{36}/36!$. The resulting margins exceed $.000453$. This file also checks rational slacks in the analytical estimates, rejects nine corruptions of the central data and three inadequate covers or truncations, and repeats the tangent test with only four angular subdivisions.

The programs certify numerical inequalities, not the analytical reductions. No finite sample substitutes for the interpolation, gap estimates, unit-section argument or local comparison.
