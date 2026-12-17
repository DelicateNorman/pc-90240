# Near-optimal probes in laboratory coordinates

Keep the notation of [the shape penalty](stability.md). If $G\le10^{-6}$, (1) implies $r\le .01$. We prove
$$
 r^2\le G/.057,\quad
 \inf_{|\eta|=1}\|z-\eta w\|_H^2\le41G,\qquad
 \inf_{\theta,\ |\eta|=1}\|\psi-\eta e^{i\theta N}w\|_2^2\le25G.
$$
In particular the laboratory estimate requires only phase and rotation, no residual squeezing of the comparison state.

## Keeping the orthogonal remainder

Choose phase so that $c=\langle w,z\rangle\ge0$ and use $z=c(w+rv_d)+y$ as in the [inner argument](inner.md). Retain half of the coercivity on $y$ in the square completion. Then
$$
 fG\ge .135\|y\|_H^2+
 (E/2-.446-.021^2/.135)r^2\ge .135\|y\|_H^2+.057r^2 .
$$
This includes $r=0$, with any direction. Thus $p=z-cw\perp w$ satisfies
$$
 \|p\|_H^2\le(\|y\|_H+\sqrt{.5}r)^2\le (1/.135+.5/.057)G .
$$
Since $\|p\|_2^2\le\|p\|_H^2/2.99$ and $1-c\le\|p\|_2$, we get
$$
 \|z-w\|_H\le(1+\sqrt{E/2.99})\|p\|_H,\qquad
 \|z-w\|_2^2=2(1-c)\le 2\|p\|_2^2 .
$$
These give the form claim and $\|z-w\|_2\le3.3\sqrt G$.

## Removing the squeeze

Write the determinant-one map as two rotations with a dilation by $e^t$ between them, $t=\tfrac12\operatorname{arctanh}(r)$, from the eigenvalues of $T^\top T$. Use the corresponding unitary product in defining $z$. The absolute generator on a Schwartz vector can be estimated by differentiating the dilation $D_t g(q)=e^{-t/2}g(e^{-t}q)$. Its skew generator is
$$
 K=-q\partial_q-1/2=((a^\dagger)^2-a^2)/2.
$$
For **any** rotation $v$ of $w$, the raised and lowered vectors are orthogonal because their indices are $2$ and $4\bmod6$. Consequently
$$
 \|Kv\|_2^2=\tfrac14\langle v,((N+1)(N+2)+N(N-1))v\rangle
 =(\|Hw\|_2^2+3)/8 .
$$
By pointwise unit length and $\int V_*=0$,
$$
 \|Hw\|_2^2=\|(E-V_*)w\|_2^2=E^2+\|V_*\|_2^2<1.22 .
$$
Indeed $\|V\|_2^2$ is the sum of squared character coefficients, below $.43^2$, and the [multiplier bound](support.md) gives $\|V_*\|_2<.431$. Thus $\|Kv\|_2<.73$. Integrating the unitary derivative gives $\|D_tv-v\|_2\le .73t$. For $0\le r\le.01$ we have $t\le .501 r$ and $r\le4.2\sqrt G$. Omit the dilation from $U_T w$ to leave a rotated $w$. The triangle inequality gives the asserted distance bound since $3.3+.73\cdot.501\cdot4.2<5$. A reflection in the reduction is harmless since conjugation fixes $w$ and reverses rotations. **budgets.py** checks these scalar margins with fractions.
