# Moving the lattice into the metric

Write $R=(Q,P)^\top$. For every real $2\times2$ matrix $T$ of determinant one there is a unitary $U_T$ with
$$
 U_T^\dagger R U_T=T R,\qquad U_T W_z U_T^\dagger=W_{Tz}.
$$
Here $z$ is identified with its real coordinate pair. Indeed by singular value decomposition it suffices to use rotations $e^{i\theta N}$ and dilations $\psi(q)\mapsto d^{-1/2}\psi(q/d)$ for $\operatorname{diag}(d,1/d)$, by direct conjugation. The second relation follows from the first since the exponent is $i\sqrt2(\Im z\,Q-\Re z\,P)$ and $T$ preserves area. These operations preserve the form domain, parity and Schwartz class (for rotations use the rapidly decreasing Hermite coefficients).

A lattice of area $2\pi$ is $T\Delta$. Its minimum of $2\|a\psi\|^2+1$ equals the infimum on **fixed** $\Delta$-feasible states of
$$
 \frac{\langle H+xL_1+yL_2\rangle}{f(s)},\qquad
 T^\top T=\frac{1}{f(s)}
 \begin{pmatrix}1+x&y\\y&1-x\end{pmatrix},\qquad
 s=(x,y),\quad r=|s|<1,\quad f(s)=\sqrt{1-r^2},
$$
where $L_1=Q^2-P^2=a^2+(a^\dagger)^2$ and $L_2=QP+PQ=i((a^\dagger)^2-a^2)$. The parametrization follows by dividing by half the trace and using determinant one. In each unit direction $d$, $d\cdot L$ has form norm at most one relative to $H$, by the matrix norm on $(Q\psi,P\psi)$. The spectrum of $H+xL_1+yL_2$ is $(2n+1)f(s)$, with the same number parities as $H$.

## A sector and a short vector

Take a shortest vector $A$, complete it to a basis (it is primitive), and subtract multiples of $A$ from its mate $B$ so $|A\cdot B|\le |A|^2/2$. Choose orientation positive, allowing reflection of the lattice to make the dot product nonnegative. Complex conjugation implements reflection and preserves the cost; the reflected triangular lattice is still triangular. Take $T$ sending $\sqrt h,\sqrt h\,\omega$ to $A,B$. Then
$$
 |A|^2\le|B|^2\le|B-A|^2,\qquad A\cdot B\ge0 .
$$
The three squared lengths divided by $h/f(s)$ are $1+x$, $1-x/2+\sqrt3 y/2$, $1-x/2-\sqrt3 y/2$. Thus, for $r>0$,
$$
 (x,y)=-r(\cos t,\sin t),\quad 0\le t\le\pi/3,\qquad
 2r\cos(\pi/3-t)\le1 .
$$
For $r\ge .51$ this yields
$$
 |A|^2\le h\frac{3-\sqrt3\sqrt{4r^2-1}}{4\sqrt{1-r^2}}<5.7 .
$$
Indeed maximize $t$ subject to the last constraint. The right side is decreasing by rationalizing the numerator: it becomes $3h\sqrt{1-r^2}/(3+\sqrt3\sqrt{4r^2-1})$. At $.51$ it is below $5.6$. We will exclude all such short vectors directly.
