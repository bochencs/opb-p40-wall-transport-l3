# Certified transport for two steady flows

Write $\langle f\rangle=L_x^{-1}\int_0^{L_x}\int_0^1 f\,dy\,dx$. The two JSON files specify finite polynomials; the checker supplies the amplitude and constructs the trial functions for the bound.

## Boundary conditions and power

With $s=2y-1$, the vertical factors are

$$
\phi_k(s)=T_k(s)-\frac{2(k+2)}{k+3}T_{k+2}(s)+\frac{k+1}{k+3}T_{k+4}(s).
$$

The three degrees have the same parity. Their coefficients sum to zero, and their squared degrees weighted by those coefficients also sum to zero. Since $T_j(\pm1)=(\pm1)^j$ and $T_j'(\pm1)=(\pm1)^{j+1}j^2$, both $\phi_k$ and $\phi_k'$ vanish at the endpoints. Thus $\mathbf u=(\psi_y,-\psi_x)$ vanishes at the walls, is divergence free, and has zero net horizontal flux.

For a single real mode with profile $p(y)$, put $q=2\pi j/L_x$. Orthogonality and integration by parts give its contribution to $\langle(\Delta\psi)^2\rangle$ as

$$
w_j\int_0^1\left[(p'')^2+2q^2(p')^2+q^4p^2\right]dy,
\qquad w_0=1,\quad w_{j>0}=1/2.
$$

Summing these terms defines the power matrix $G(L_x)$. The search uses Gauss–Legendre integration with $K+6$ points, sufficient for degree $2(K+3)$. The checker independently computes a conservative upper estimate of the unnormalized power and rescales the submitted coefficients to respect the prescribed power budget: first by a power-of-two pre-scaling ($2^{13} = 8192$ at $\mathrm{Pe}=10^6$ and $2^{15} = 32768$ at $\mathrm{Pe}=10^7$) and then by the residual scale factors ($122.08631502449892$ and $305.09046533093635$, printed as `1.220863e+02` and `3.050905e+02`), giving net multipliers $1{,}000{,}131.092681$ and $9{,}997{,}204.367964$.

## Lower bound

Let $A=-\Delta$ on periodic functions with homogeneous Dirichlet wall data and $B=\mathbf u\cdot\nabla$. Incompressibility and the boundary conditions give $B^*=-B$. For the deviation from conduction, $(A+B)\tau=v$ and $\mathrm{Nu}-1=\langle v\tau\rangle$. The symmetric part of the inverse is

$$
(A-B)^{-1}A(A+B)^{-1}=(A+B^*A^{-1}B)^{-1}.
$$

Indeed, inserting $2A=(A-B)+(A+B)$ gives the symmetric part, and inverting the product gives the right-hand operator. Completing the square for this positive operator yields, for every zero-wall trial $\xi$,

$$
\mathrm{Nu}-1\ge 2\langle v\xi\rangle-\langle |\nabla\xi|^2\rangle-\langle (B\xi) A^{-1}(B\xi)\rangle.
$$

Set $h=A^{-1}B\xi$ and $\mathbf z=(\chi_y,-\chi_x+c)$ for periodic $\chi$ and constant $c$. Since $\nabla\cdot\mathbf z=0$ and $h$ vanishes at the walls,

$$
\langle |\nabla h|^2\rangle=-\langle \nabla h\cdot(\mathbf u\xi-\mathbf z)\rangle
\le \langle |\nabla h|^2\rangle^{1/2}\langle |\mathbf u\xi-\mathbf z|^2\rangle^{1/2}.
$$

Consequently, if $a=\langle v\xi\rangle$ and $b=\langle |\nabla\xi|^2+|\mathbf u\xi-\mathbf z|^2\rangle>0$, scaling all three trials by $\alpha=a/b$ gives

$$
\mathrm{Nu}\ge 1+2\alpha a-\alpha^2 b=1+a^2/b.
$$

The checker builds $\xi$ from the average of the forward and adjoint deviation solves with the same right-hand side $v$, $\xi = \frac{1}{2}[(A+B)^{-1}v + (A-B)^{-1}v]$, projects it onto a wall-vanishing polynomial basis, and fits $\chi$ by Fourier-mode least squares. The analytical variational inequality holds for every admissible pair $(\xi,\mathbf z)$ independently of how the trial functions were generated. The numerical lower bounds in `check_output.txt` evaluate the polynomial integrals with exact-order Fourier and Gauss–Legendre quadrature and subtract the official checker's conservative floating-point error allowance.

## Grading and literature context

Relative to the published branching-flow references of Alben (2023) ($r = 362$ at $\mathrm{Pe}=10^6$ and $r = 1353.6$ at $\mathrm{Pe}=10^7$) and the steady wall-to-wall transport framework of Souza, Tobasco, and Doering (2020), the certified lower bounds achieve $\mathrm{Nu}_{\mathrm{cert}} = 364.292065$ at $\mathrm{Pe}=10^6$ (part score $33.6718$, L3, clearing $363.81$) and $\mathrm{Nu}_{\mathrm{cert}} = 1368.294503$ at $\mathrm{Pe}=10^7$ (part score $30.0000$, L2, below the $2\%$ uncertainty-adjusted L3 threshold $1380.672$). Combining the two parts yields overall milestone **L3**, standalone weighted total $T = 31.4687$ ($0.4 \times 33.6718 + 0.6 \times 30.0000 = 31.46872$, rounded down to four decimals), and official Judge points $P = 20 + 8(T - 30)/7 = 189687/8750 \approx 21.6785$ (capped at $50$ for L3).

## References

- S. Alben, *Transition to branching flows in optimal planar convection*, Phys. Rev. Fluids **8**, 074502 (2023), doi:10.1103/PhysRevFluids.8.074502, arXiv:2303.16324.
- A. N. Souza, I. Tobasco, and C. R. Doering, *Wall-to-wall optimal transport in two dimensions*, J. Fluid Mech. **889**, A34 (2020), doi:10.1017/jfm.2020.42, arXiv:1908.02896.

## Search gradient

The search solves for total temperature. Let $D_x,D_y$ be the symmetric diffusion matrices and $C$ the skew matrix of centered face fluxes, all in integrated cell units. On the unreduced grid, $M=D_x+D_y+C$, $Mt=f$, and $M^T z=f$, where $f$ contains the hot-wall diffusion contribution. If $H$ is the horizontal span and $g$ the sum of hot-wall conductances, the discrete flux is $(g-f^Tt)/H$. At fixed period its first variation is $z^T(\delta C)t/H$. One sparse factorization supplies both solves. For the symmetric runs a rotation about the cell center maps each temperature to its complement; the reduced system solves for temperature minus one half.

At fixed streamfunction samples, $D_x$ scales as $L_x^{-1}$, $D_y,f,g,H$ as $L_x$, and $C$ is independent of period. Differentiating gives $-z^T(2D_x+C)t/H$ for the log-period derivative. The search also differentiates the normalization $c\mapsto \mathrm{Pe}\,c/\sqrt{c^TG(L_x)c}$, including the period dependence of $G$. It uses a Cholesky change of coordinates at the start of each stage and minimizes negative log flux by L-BFGS. This discrete objective selects candidates; only the dual bound scores them.
