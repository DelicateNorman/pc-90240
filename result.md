# The triangular optimizer at area $2\pi$

**Xinglang Zhang and Zhiqing Cui**. Partial solution proposed for [PC-90240, original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2450). All terminating decimal bounds are exact. Inner products are linear in the second entry.

Use $a=(Q+iP)/\sqrt2$, $Q=q$, $P=-i\partial_q$, $N=a^\dagger a$ and $W_z=\exp(za^\dagger-\bar z a)$. The state is any unit vector in the form domain of $H=2N+1=Q^2+P^2$. It is feasible for $\Lambda$ when every nonzero lattice displacement has zero expectation. Let $m(\Lambda)$ be the infimum of $\|a\psi\|^2$ on such states.

**Theorem.** Among all lattices of area $2\pi$ the unique minimizer, modulo rotations, is
$$
 \Delta=\sqrt h(\mathbb Z+\omega\mathbb Z),\qquad
 h=4\pi/\sqrt3,\qquad \omega=e^{i\pi/3}.
$$
Moreover
$$
 0.0068200468171998<m(\Delta)<0.0068200468171999 .
$$
Its optimal probe is unique up to constant phase. In position space it can be taken real, even and Schwartz. Only number indices divisible by six occur.

The earlier [question materials](https://github.com/DelicateNorman/oscillator-lattice/tree/3160613efe77393d4559fcc37f744ea830d9d571) left a continuum of competitors at this area. We do **not** settle the question for all real $\delta>1$.

## Strategy

Move lattice deformations into the oscillator form, keeping the constraints fixed. Near zero deformation, finite precision alone cannot prove strictness. We recover an **exact** supporting potential at the center by controlling a unit section's normal multiplier. A linear response estimate then works down to arbitrarily small nonzero deformation. Away from zero, lower bounds on the entire Hilbert space at finitely many points are enough by affine interpolation. A separate estimate handles the noncompact end.

The strategy adapts parts of [our argument on Wilson windows](https://github.com/DelicateNorman/wilson-sharp/tree/5204bd738424d4455a0922f425c911e9c08e3364). Here the state is unrestricted, the shape has two parameters, the lattice is oblique and all numerical certificates are new. The proof below uses no result on the value, attainment or uniqueness in that problem.
