# Two outer barriers

Here $U=1.0136400936343998>E$. We use **cover.py**. All inequalities checked at discrete points below imply bounds on continuous sets.

## Short displacement

If the lattice has a vector of squared length $x\le3$, project a feasible state of photon cost $m$ against the vacuum. The trace norm of the difference of their rank-one projectors is $2\sqrt{1-|\langle0|\psi\rangle|^2}\le2\sqrt m$ by diagonalization on their span. Testing on the displacement gives $e^{-x/2}\le2\sqrt m$ and $m>.006821$.

For $3\le x\le5.7$ use $d=1/4$, $e=.006821$, rotate that generator to $\sqrt x$, and put $C=(W_{\sqrt x}+W_{-\sqrt x})/2$. We show $N+dC-e>0$. It preserves parity and the odd bound is $1-d-e>0$. On even vectors, the vacuum diagonal entry is $de^{-x/2}-e$ (the exponential uses Euler's number); on its orthogonal complement we have $N-d-e>0$. Complete the square in the complement. It suffices to check
$$
 d\exp(-x/2)-e-\sum_{\substack{n\ge2\\ n\ {\rm even}}}
 \frac{d^2\exp(-x)x^n}{n!(n-d-e)}>0,
$$
since $\langle n|C|0\rangle=\exp(-x/2)x^{n/2}/\sqrt{n!}$ for even $n$. Split into 270 closed intervals of length $.01$. Through $n=42$ use interval evaluation and for $n\ge44$ subtract $2d^2 6^{44}/44!$ by a geometric bound. Every margin exceeds $.0003$. The spectral minimum is attained by compact resolvent (bounded perturbation of $N$), so the strict gap gives $2m(\Lambda)+1\ge1+2e>U$. By [geometry](geometry.md) this covers $r\ge.51$.

## Moderate deformations

For $s=(x,y)$, on the **fixed** triangular lattice consider
$$
 A_s=H+xL_1+yL_2+V_s .
$$
The potential now has coefficients $.173,-.0015,-.0027$ on every point of the orbits of $(1,0),(1,1),(2,0)$ respectively, plus $rP_d$ with $s=rd$ as in the [response](finite.md). This is affine in $s$. For $r\le.52$ the nearest coefficients remain positive and their changes sum to zero, so $\|V_s\|_\infty<1.07$. Odd energies are at least $3f(s)-1.07>U$. The second even eigenvalue is at least $\beta=5f(s)-1.07$ by min-max.

Use the directions $t=j\pi/24$, $j=0,\ldots,8$, in $s=-r(\cos t,\sin t)$. Start at $.009$ and replace $r$ by $\min(6r/5,.515)$ until $r\ge .514$. At each of the 216 nodes use a unit even trial $u_s$ with number indices through 50. The code sets the vacuum component to one before normalization, choosing the other coefficients approximately by zeroing rows $2,4,\ldots,50$ of $(A_s-U f(s))u_s$ (even rows only). The midpoint of the ball solve is used only to pick coefficients. **Any** such trial is allowed. Retain index 52 for the differential part and use full convolutions for the squared norm.

With mean $\mu_s$ and variance $\rho_s^2$ the checks give $\mu_s<\beta$ and the lower bound
$$
 b_s=\mu_s-\rho_s^2/(\beta-\mu_s)
$$
on the even ground eigenvalue $\lambda$. Indeed $(X-\lambda)(X-\beta)$ is nonnegative on the even spectrum; take its trial expectation.

Connect consecutive radii on each ray and consecutive rays by straight chords at each radius. For each of the 184 quadrilaterals take $a$ the mean of the four vertices. The computation checks at **each** vertex $s$
$$
 b_s>U\frac{1-a\cdot s}{f(a)} .
$$
The right side is the affine tangent majorant of $U f(s)$ by concavity. Each fixed even unit vector has affine expectation of $A_s$, so the strict inequality holds throughout the convex hull, with the minimum vertex margin. Odd energies already exceed $U$. On any feasible state the potential drops out. These cells cover the entire sector $.01\le r\le .51$: each pair of successive rays is filled between the innermost and outermost chords, the inner chord lies within radius $.009$, and the outer chord is at distance $r_{\rm last}\cos(\pi/48)>.51$.

Together with the [inner comparison](inner.md) this excludes every reduced $s\ne0$. At zero the change of lattice is a rotation, and [simplicity](support.md) proves the remaining assertions.
