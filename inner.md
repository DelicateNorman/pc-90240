# Strict comparison down to the center

For unit $d$ write $\zeta=d_1+i d_2$ and let $v_d$ be the response vector $v$ in the [finite estimates](finite.md) with indices $2\bmod 6$ multiplied by $\zeta$ and indices $4\bmod 6$ by $\bar\zeta$. In particular $v_d\perp w$. The three estimates there extend to **every** unit direction. Indeed the maps $d\mapsto v_d,B_d$ are real linear and equivariant: applying $e^{i\pi N/3}$ to vectors and conjugating operators by it acts on $d$ by a rotation of $2\pi/3$, by the raising coefficients and the displacement angles. Since $H,A,u$ are invariant, each checked expression is a real quadratic form invariant under that planar rotation, hence a multiple of $|d|^2$. Likewise $\langle w,B_dw\rangle=0$ by linear invariance. The form norm of $B_d$ relative to $H$ is at most $1+6\cdot .3=2.8$.

Let $s=rd$, $0<r\le.01$, and put $T=H+V_*-E+rB_d$. Its difference from $A-\mu$ has form norm less than $.029$ by the [support estimates](support.md). Thus on $y\perp w$,
$$
 \langle y,Ty\rangle\ge .27\|y\|_H^2,\qquad
 |\langle y,Tv_d+B_dw\rangle|
 \le (.0002+.029\sqrt{.5}+2.8\cdot10^{-7})\|y\|_H<.021\|y\|_H
$$
for nonzero $y$, and
$$
 \langle v_d,Tv_d\rangle+2\Re\langle v_d,B_dw\rangle
 \ge-.431-.029\cdot .5-5.6\sqrt{.5}\cdot10^{-7}>-.446.
$$

Write any feasible state as $z=c(w+r v_d)+y$ with $c=\langle w,z\rangle$ and $y\perp w$. Since $Tw=r B_dw$ and $|c|\le1$, expansion and a scalar square completion give
$$
 \langle z,Tz\rangle\ge .27\|y\|_H^2-2|c|r\cdot .021\|y\|_H-.446|c|^2r^2
 \ge-(.446+.021^2/.27)r^2>-.448 r^2 .
$$
All multiplier terms have zero expectation on $z$. Therefore
$$
 \langle z,(H+xL_1+y_s L_2)z\rangle>E-.448 r^2>E\sqrt{1-r^2},
$$
where $y_s$ is the second component of $s$ (to distinguish it from the vector above). The positive margin is uniform in the state for each $r>0$.
