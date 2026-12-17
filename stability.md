# A quantitative shape penalty

We now strengthen the preceding result, using the same normalization. Given a lattice of area $2\pi$, use **any** reduced representative $s$ as in [the sector reduction](geometry.md). Let $\psi$ be any feasible laboratory input for this lattice, $z=U_T^\dagger\psi$ its triangular pullback (first conjugate the input if the reduction uses reflection), and put
$$
 G=2(\|a\psi\|^2-m(\Delta)),\qquad r=|s|,\qquad f=\sqrt{1-r^2}.
$$
Then
$$
 \boxed{\quad .01\,r^2/f\ \le\ 2(m(\Lambda)-m(\Delta))\
 \le\ E\,r^2/((1+f)f) .\quad} \tag{1}
$$
In particular the gap is quadratic at zero and grows like $1/f$ at the other end, with constants independent of shape. The upper bound follows by taking $z=w$ since its $L_1,L_2$ expectations vanish by symmetry and $1/f-1=r^2/((1+f)f)$.

For $r\le.01$ the [inner proof](inner.md) gives $fG\ge (E/2-.448)r^2$. For $.01\le r\le.518$ take the first [outer check](outer.md) with the cap on radii increased to $.52$. The outer chord now reaches beyond $.518$. The check **stable.py** gives
$$
 b_s-U(1-a\cdot s)/f(a)>.0123\,|s|^2
$$
for every vertex in each quadrilateral with vertex mean $a$. Subtracting $.01|s|^2$ in addition to the tangent still gives positivity throughout by convexity of the subtracted expression. Odd energies exceed $U+.01$. Thus $fG\ge .01r^2$. Independently **recheck.py** uses the [vacuum complement test](audit.md) with 13 angular subdivisions, 29 geometric radii to $.52$ and the extra $.01r^2$ in the required height. All 364 cells pass.

## Larger shapes including the cusp

For $.518\le r\le .95$ split at $.530,.560,.620,.720,.850$. For each band $[a,b]$ the shortest squared length $x$ and required photon threshold obey
$$
 x\le C(a)\sqrt{1-a^2},\qquad
 \frac{U-1+.01r^2/f}{2}\le e_b=\frac{U-1+.01 b^2/\sqrt{1-b^2}}2,
 \qquad C(a)=\frac{3h}{3+\sqrt3\sqrt{4a^2-1}} .
$$
Use the short-vector cosine argument on 512 equal intervals starting at zero, with $e_b$ in place of $e$; all bands pass. A second computation in **budgets.py** rounds the six upper bounds on $x$ up to $(216,205,187,161,127,86)/40$, and the photon thresholds up to $(85,88,94,107,138,214)/10000$, using rational square root bounds and $3.14<\pi<22/7$. It uses the rational test in [the audit](audit.md), now with $1/40$ intervals, Taylor orders 27 and 36, and tail starting at 38.

For $r\ge.95$, $x\le C(.95) f$. Rotate the shortest vector to $i\sqrt{x}$. Its integer multiples impose zero nonconstant Fourier coefficients on the position law modulo $p=\sqrt2\pi/\sqrt x$, by the Weyl formula. This reduced law is uniform, so the second moment is at least $p^2/12$ by taking representatives in $[-p/2,p/2]$. Therefore
$$
 fG\ge\frac{\pi^2}{6C(.95)}-U\sqrt{1-.95^2}>.12>.01r^2 .
$$
This completes (1).
