# Finite estimates at the center

We specify the data, the inequalities checked by **central.py**, and their justification. For a finite real even array $c$ write $V(c)=\sum_p c_p W_p$. When $c_0=0$ this is a real mean-zero multiplier in the section coordinates, with sup norm at most $\sum|c_p|$. Feasible states have zero expectation against it.

Use **witness.json**. In the number basis normalize the 33 integers in the field **u** by their Euclidean norm, on indices $0,6,\ldots,192$, to get $u$. Divide the eight integers in **weights** by $10^{16}$; assign each to **every** point of the orbit under rotations by $\pi/3$ and conjugation of the corresponding representative
$$
 (1,0),(1,1),(2,0),(2,1),(3,0),(2,2),(3,1),(4,0)
$$
in that order. Use zero elsewhere. Denote this potential by $V$ and set
$$
 A=H+V,\quad \mu=\langle u,Au\rangle,\quad R_u=(A-\mu)u .
$$
The verification gives
$$
\begin{gathered}
 \|V\|_\infty<1.07,\quad \langle 0|u\rangle>.999,\quad \|u\|_H^2<1.02,\\
 1.01364009363439969<\mu<1.01364009363439970,\qquad
 \|R_u\|_2^2<3.3\cdot10^{-17}.
\end{gathered}
$$

For a unit direction $d=(d_1,d_2)$, define
$$
 P_d=-.3\sum_{|\lambda_p|^2=h}(d_1\cos 2\theta_p+d_2\sin 2\theta_p)W_p,\quad
 B_d=d\cdot L+P_d,\qquad \theta_p=\arg\lambda_p .
$$
For $d=(1,0)$ take $v$ from the 23 integers **v** divided by $10^{16}$, placed in increasing order on the even indices up to 68 not divisible by six. For this direction the check gives
$$
 \|v\|_H^2<.5,\quad \|(A-\mu)v+B_du\|_2^2<4\cdot10^{-8},\quad
 \langle v,(A-\mu)v\rangle+2\Re\langle v,B_du\rangle>-.431 .
$$

## Matrix elements and full residuals

For $z=\lambda_p$ use normal ordering $W_z=e^{-|z|^2/2} e^{za^\dagger}e^{-\bar z a}$. For row $m+b$ and column $m$ this gives
$$
 \langle m+b|W_z|m\rangle
 =e^{-t/2} z^b\sqrt{m!/(m+b)!}\,L_m^{(b)}(t),\quad t=|z|^2,\quad
 L_m^{(b)}(t)=\sum_{j=0}^m\binom{m+b}{m-j}\frac{(-t)^j}{j!}.
$$
For a positive real shift $\sqrt t$ the normalized values $F_m$ satisfy
$$
 \sqrt{(m+1)(m+b+1)} F_{m+1}
 =(2m+b+1-t)F_m-\sqrt{m(m+b)}F_{m-1}
$$
by the finite sum, starting at $F_{-1}=0,\ F_0=e^{-t/2}t^{b/2}/\sqrt{b!}$. Multiply by $e^{ib\theta_p}$ and sum. On even indices each shift's compression is Hermitian since $W_z^\dagger=W_{-z}$ is related by parity. This is the calculation in **common.py**.

For a residual $p+Vv+P_du$ with $p$ a finite vector, use the ordinary cross terms with $p$ and the exact expression
$$
 \langle v,V^2v\rangle+2\Re\langle v,VP_du\rangle+\langle u,P_d^2u\rangle .
$$
Form the potentials' products by **full convolution before compression**. The number operator is diagonal and the raising-by-two coefficient of $d\cdot L$ from $n$ is $(d_1+i d_2)\sqrt{(n+1)(n+2)}$, with conjugate transpose for lowering. The response uses indices up to 196 to include $L_1u$. For $R_u$ only multiples of six are needed because $A$ commutes with rotation by $\pi/3$. Thus no omitted part of a displacement is treated as zero in computing a norm.

## All lattice constraints

Let $\eta,\tau,\sigma$ denote the sums of $|\langle u,W_p u\rangle|$ over $p\ne0$ with weights $1,|\lambda_p|,|\lambda_p|^2$ respectively. We verify
$$
 \eta<10^{-9},\qquad \tau<1.3\cdot10^{-8},\qquad \sigma<1.6\cdot10^{-7}.
$$
Shell $l=\max(|p_1|,|p_2|,|p_1+p_2|)$ has $6l$ points and representatives $(l-j,j)$ for $0\le j\le l/2$ by the triangular symmetries. The correlations are constant on each orbit because $u$ is real in the number basis and invariant under the rotation; they are real by parity. Sum through shell 18. On the rest $t_l=3hl^2/4\le|\lambda_p|^2\le 3hl^2$. A common shell majorant is
$$
 G_l=6l\,(3hl^2)\,33\ \frac{t_l^{192}}{192!}
 \exp(-t_l/2+192^2/t_l).
$$
Indeed for indices $a,b\le192$ expand the generating function
$$
 \sum_{a,b\ge0}\langle a|W_z|b\rangle\frac{X^a Y^b}{\sqrt{a!b!}}
 =e^{-t/2}\exp(XY+zX-\bar zY).
$$
The absolute term with $j$ copies of $XY$ is bounded by the zero-copy term times $(192^2/t)^j/j!$. Use increase of $t^{a/2}/\sqrt{a!}$ up to 192, decrease of $t^{192}e^{-t/2}$ here, and $\|u\|_{\ell^1}^2\le33$. The check verifies $2G_{19}<10^{-40}$ and the ratio bound $\exp(387/l-3h(2l+1)/8)<1/2$ for $l\ge19$.

## Repair without losing the bound

On sections write $|u|^2=1+R$. The preceding sums give
$$
 \|R\|_\infty\le\eta,\quad \|\nabla R\|_\infty\le\sqrt2\,\tau,\qquad
 \|\nabla^2_{\rm Lap} R\|_\infty\le2\sigma ,
$$
where $\nabla^2_{\rm Lap}=\nabla\cdot\nabla$. The smooth section $q=(1+R)^{-1/2}u$ is feasible. Differentiation gives
$$
 \|q-u\|_2\le d_0=(1-\eta)^{-1/2}-1,\qquad
 \|q-u\|_H\le D_0=d_0\|u\|_H+\tau/\sqrt{2(1-\eta)^3}.
$$
Both vectors have norm one. Use $\langle q,Vq\rangle=0$ and expand $A-\mu$ at $u$. With the actual enclosures in the code this gives
$$
 E\le \langle q,Hq\rangle\le\mu+2\|R_u\|_2 d_0+D_0^2+1.07d_0^2<\mu+9\cdot10^{-17}.
$$
