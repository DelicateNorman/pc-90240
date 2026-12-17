# The sphere constraint

Here and below work on the fixed $\Delta$. Define $T_0$ by columns $(\sqrt h,\sqrt h\,\omega)/\sqrt{2\pi}$ in real coordinates. First apply $U_{T_0}^\dagger$, then rescale $q=\sqrt\pi\,t$ unitarily to get a window $g(t)$. Identify it with the section
$$
 u_j(X,Y)=\sum_{\ell\equiv j\bmod 2}g(X+\ell)e^{\pi i\ell Y},\qquad j=0,1.
$$
Use Lebesgue measure on the unit square. This is unitary by Parseval and Fourier inversion in $Y$ for each parity. We have the transitions
$$
 u(X+1,Y)=e^{-\pi iY}\begin{pmatrix}0&1\\1&0\end{pmatrix}u(X,Y),\qquad
 u(X,Y+1)=\operatorname{diag}(1,-1)u(X,Y).
$$
They are consistent because the two matrices anticommute. For $p=(j,l)$ set $\lambda_p=\sqrt h(j+\omega l)$, $W_p=W_{\lambda_p}$ when the index is a pair. These act as multiplication by $e^{2\pi i(jY+lX)}$: before the series, the action on $g$ is translation by $2j$ and modulation by $l$ cycles, with constant phase $e^{-2\pi i jl}=1$. In particular $W_pW_{p'}=W_{p+p'}$. Feasibility including normalization is exactly $|u|=1$ almost everywhere by Fourier uniqueness for $|u|^2\in L^1$.

## Derivatives

Write $D=(iP,iQ)^\top$ in the section representation. With $J$ the matrix interchanging coordinates,
$$
 D=B\binom{\partial_X}{\partial_Y+i\pi X},\qquad
 B=\pi^{-1/2}J T_0 J,\qquad H=-D_1^2-D_2^2,\qquad [D_1,D_2]=i .
$$
These follow by conjugation; the derivatives respect the transitions. Write $\nabla=B(\partial_X,\partial_Y)^\top$ on scalars. Its squared frequency on the character of $W_p$ is $2|\lambda_p|^2$ by the formula for $B$. Pointwise lengths satisfy $|\nabla |u||\le |Du|$ a.e. Use $\|u\|_H=\|Du\|_2$ for the oscillator form norm.

The form domain is exactly the locally $H^1$ sections. In the forward direction approximate in the oscillator form by compactly supported smooth functions, and use the formulas for $D$ and the transitions on bounded patches. Conversely the parity Fourier coefficients in $Y$ give the window on unit intervals with matching traces by the first transition; Parseval for the two derivatives gives $g',tg\in L^2$. Smooth sections correspond exactly to Schwartz windows: integration by parts in $Y$ any number of times gives rapid decay of coefficients and all $X$ derivatives, with boundary terms canceling by the second transition. The first transition matches the derivatives across seams. The converse follows by termwise differentiation.

## A minimizer and its equation

The [finite estimates](finite.md) give a feasible smooth section. A minimizing sequence has bounded $H$ form, hence a strongly convergent $L^2$ subsequence by the number basis tail bound. Feasibility is closed and the energy lower semicontinuous. Write $w$ for a minimizer and $E=2m(\Delta)+1$.

For every bounded form-domain section $\varphi$, vary $w$ to $(w+t\varphi)/|w+t\varphi|$ for small real $t$. Differentiation under the integral is valid by the Sobolev chain rule and domination using the uniform positive lower bound on the denominator. Since $w\cdot D_iw=0$, with dots denoting real inner products, this gives
$$
 \int Dw\cdot D\varphi=\int |Dw|^2(w\cdot\varphi),\qquad
 Hw=Mw,\quad M=|Dw|^2,\quad \int M=E .
$$
It holds on disks across seams as well: extend local compactly supported tests on small disks by the transitions. Locally take linear coordinates with ordinary derivatives $\nabla$. Then $D_i=\partial_i+A_i$ with smooth scalar imaginary $A_i$. The measure changes by a constant. At first $M$ is only integrable; [the next argument](regularity.md) upgrades $w$ to smoothness before we use $M$ in $L^2$.
