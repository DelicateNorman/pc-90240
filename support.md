# An exact supporting potential

Let $w$ be the [smooth minimizer](section.md), with $M=|Dw|^2$ and $V_*=E-M$. This potential has mean zero and $(H+V_*)w=Ew$. We must prove that this is a simple ground state in the **whole** space, and control how close the exact and approximate potentials are.

## Closeness of the probe

After a phase choice write $w=a u+p$ with $a\ge0$, $p\perp u$, $t=\|p\|_2$. The squared vacuum component of $p$ is at most $(1-.999^2)t^2$. Thus $\|p\|_H^2\ge2.99t^2$ by the gap to the first excited level 3. Since $\mu<1.014$ and $\|V\|_\infty<1.07$, the [finite estimates](finite.md) give
$$
 .9 t^2-1.2\cdot10^{-8}t\le E-\mu<9\cdot10^{-17}.
$$
Here $\langle w,Aw\rangle=E$. Completing the square gives $E-\mu\ge-4\cdot10^{-17}$. In particular
$$
 1.0136400936343996<E<1.0136400936343998,\qquad t<2\cdot10^{-8}.
$$
Also $\|p\|_H^2<9\cdot10^{-17}+1.2\cdot10^{-8}t+2.084t^2$. Since $1-a\le t^2$, $g=w-u$ satisfies $\|g\|_2<3\cdot10^{-8}$ and $\|g\|_H<10^{-7}$. Thus $|\langle0|w\rangle|>.998$, giving $\|z\|_H^2\ge2.99\|z\|_2^2$ for $z\perp w$.

## Closeness of the multiplier

For any smooth section or list of sections $z$ we have
$$
 \|z\|_4^2\le\|z\|_2(\|z\|_2+5\|Dz\|_2),\qquad
 \sum_{i,j}\|D_iD_j z\|_2^2=\|Hz\|_2^2+2\|z\|_2^2 .
$$
For the first bound, the periodic function $|z|^2$ is bounded by its horizontal average plus the horizontal integral of the absolute horizontal derivative. Use the vertical bound for a second factor, multiply and integrate. Use Cauchy–Schwarz and $\|B^{-1}\|=\sqrt{\pi\sqrt3}<2.5$ from the section coordinates to control each ordinary derivative by $5|z||Dz|$. For the second identity integrate by parts and commute $H$ past $D_1,D_2$ in $\sum_j\langle D_jz,HD_jz\rangle$. The commutators are $2iD_2,-2iD_1$; their contribution is $-2i[D_1,D_2]=2$ in the form. No boundary term survives the transitions.

Set $m_0=\mu-V$ and $b=\|M-m_0\|_2$. The product rule gives
$$
 |Du|^2=m_0|u|^2+u\cdot R_u+\tfrac12\nabla^2_{\rm Lap} |u|^2 .
$$
Thus $\||Du|^2-m_0\|_2\le2.084\eta+\sqrt{1+\eta}\,6\cdot10^{-9}+\sigma<2\cdot10^{-7}$, so $\|Du\|_4<1.5$. Also $Hg=(M-m_0)w+m_0g-R_u$, giving $\|Hg\|_2<b+10^{-7}$ by pointwise unit length. For $\xi=\|Dg\|_4$ the two differential bounds give
$$
 \xi^2\le \|g\|_H(\|g\|_H+5\sqrt{\|Hg\|_2^2+2\|g\|_2^2})
 \le5\cdot10^{-7}(b+2\cdot10^{-7}).
$$
Expanding $|Dw|^2$ now gives $b\le2\cdot10^{-7}+3\xi+\xi^2$. This forces $b<10^{-4}$: after division by $b$ the resulting upper bound on the right decreases and is below $.22$ at $10^{-4}$. Hence $\|V_*-V\|_2<.00011$. By Hölder and $\|z\|_4^2\le6\|z\|_H^2$, extending by density,
$$
 |\langle z,(V_*-V)y\rangle|\le .00066\|z\|_H\|y\|_H .
$$

## Simplicity

For $z\perp w$,
$$
 \langle z,(H+V_*-E)z\rangle\ge .99934\|z\|_H^2-2.084\|z\|_2^2
 \ge .30\|z\|_H^2 .
$$
Since $w$ is an eigenvector, it spans the ground space. Every feasible state has zero expectation of $V_*$ by the unit-section constraint. Thus $w$ is the only optimizer up to phase. Rotate its phase to make its nonzero vacuum coefficient positive. Conjugation and $e^{i\pi N/3}$ preserve feasibility, energy and that coefficient, hence fix $w$. This proves the reality and number-index claims, including parity. When estimating $w-u$ keep the earlier phase choice: it too is real with positive vacuum coefficient since the overlap with the real $u$ is positive and $w$ is close to $u$.
