# Finite-volume heat conduction in a fixed disk

## 1. Heat balance on one control volume

Place a uniform Cartesian grid over the disk. Each grid square intersects the disk in a control volume $C_i$ of area $V_i$. A full interior cell has four straight faces. A cell cut by the circular wall can also have a curved face. The unknown $\bar T_i$ is the **area-averaged temperature** over $C_i$.

Assume unit thickness and unit volumetric heat capacity. Integrating the heat equation $\partial_t T=\alpha\nabla^2 T$ over $C_i$ and applying the divergence theorem gives

$$
V_i\frac{d\bar T_i}{dt}
=\sum_{f\subset\partial C_i}
\underbrace{\alpha\int_f \nabla T\cdot n_i\,ds}_{F_{if}} .
$$

Here $n_i$ points out of the cell. If temperature increases in that direction, heat flows into the cell from the warmer material outside it. With this sign convention, $F_{if}>0$ denotes a heat input. Because the disk is fixed, $V_i$ stays constant throughout the solve.

The disk has center $(0.468,0.365)$, radius $R=0.203$, and thermal diffusivity $\alpha=0.008$. Its initial interior temperature is $T_0=0$, and the wall is held at $T_w=1$ from $t=0$ onward. The code uses the relative temperature $u=(T-T_w)/\Delta T$, where $\Delta T=T_w-T_0$. Thus $u=-1$ initially in the interior and $u=0$ at the wall. The fluxes below are expressed in terms of $u$. Multiplying them by $\Delta T$ gives the heat input rate on the original temperature scale.

## 2. One flux per shared face

Consider two full cells sharing a vertical face of length $\ell$. Cell $i$ lies on the left and cell $j$ on the right. A two-point approximation with center spacing $h$ illustrates the sign convention:

$$
F_{if}\approx \alpha\,\ell\,\frac{\bar u_j-\bar u_i}{h},
\qquad F_{jf}=-F_{if}.
$$

For a smooth temperature field on this uniform grid, the two-point slope approximates the face-averaged normal derivative with error $O(h^2)$. The integrated flux error is therefore $O(\alpha\ell h^2)$. The fixed-disk demo uses the cubic reconstruction derived below.

If the right cell is hotter, the two-point formula gives a positive heat input to the left cell. For either reconstruction, the shared flux enters the two cell equations with opposite signs. Summing over all cells cancels every interior contribution, leaving only heat entering through the circular wall.

### 2.1 Fit a cubic to cell averages

Take the vertical face between grid cells $(i,j)$ and $(i+1,j)$, oriented to the right. Place the origin at the midpoint $(x_f,y_f)$ of the **full grid face**, and measure distance in grid widths $h=1/n$. Write $\xi=(x-x_f)/h$, $\eta=(y-y_f)/h$. In the order used by Julia's `basis`, the cubic is $p=\phi^T c$, where

$$
\phi=(1,\xi,\eta,\xi^2,\xi\eta,\eta^2,\xi^3,\xi^2\eta,\xi\eta^2,\eta^3)^T .
$$

The data for a nearby cell $C_k$ consist of one number, its mean temperature $d_k=\bar u_k$. To predict that measurement, average the polynomial over the same cell. This gives one row of a matrix $H$ with ten columns:

$$
H_{km}=\frac{1}{V_k}\int_{C_k}\phi_m\,dA,
\qquad \bar p_k=\sum_{m=1}^{10}H_{km}c_m .
$$

For example, if the cell immediately to the left of the face is full, it spans $-1\le\xi\le0$. Its entry for $\xi^2$ is $\int_{-1}^{0}\xi^2\,d\xi=1/3$. Evaluating at the cell center would give $1/4$ and would misrepresent the measured average. For a cut cell, `volume_row` integrates over the intersection with the disk and divides by its area. Julia stores these moments about each cell's own grid center in `geo.vol`. The following line translates them to the common face origin. [Cell moments and coordinate shift](CutCellGeometry.jl)

~~~julia
push!(rows,shift_moments(geo.vol[x,y],dx,dy))
~~~

A nearby cell touching the circular wall contributes a second row: the ten basis functions averaged along its wall arc, with observed value $d_k=u_w=0$. Stack all cell and wall observations into $d$. Let $D$ be diagonal with entries `weights[k]`, equal to $\max(1,\sqrt{dx^2+dy^2})^{-5}$ for the grid-center offset $(dx,dy)$ in grid units. The fitted coefficients minimize $\|D(Hc-d)\|_2^2$. In `wls_stencil`, `A` denotes the local matrix $DH$. The code tries successively larger neighborhoods until it has at least ten rows and the smallest singular value is at least $10^{-11}$ times the largest. [Weighted fit](Reconstruction.jl)

### 2.2 Integrate the fitted gradient over the open face

The circle clips the vertical face to $\xi=0$, $a\le\eta\le b$, where `disk_face_target` computes `a,b` in $[-1/2,1/2]$. The physical open length is $h(b-a)$. Because $\partial_x=h^{-1}\partial_\xi$ and $ds=h\,d\eta$, the two factors of $h$ cancel in the integrated flux. Define a ten-entry vector $g$ by integrating each basis derivative:

$$
g_m=\int_a^b\partial_\xi\phi_m(0,\eta)\,d\eta,
\qquad F_{if}=\alpha\,g^T c .
$$

For example, $\phi_2=\xi$ gives $g_2=b-a$, while $\phi_9=\xi\eta^2$ gives $g_9=(b^3-a^3)/3$. In Julia, `target` is $g$. For this vertical face `(di,dj)=(1,0)`, so `normal_basis(dj*v,di*v,di,dj)` evaluates all ten derivatives at $(0,v)$ in direction $(1,0)$. The same call handles a horizontal face by swapping the directions. The two Gauss points integrate the quadratic derivatives exactly. [Cut-face quadrature](Reconstruction.jl)

~~~julia
target = ZERO
for z in (-1/sqrt(3),1/sqrt(3))
    v = (a+b+(b-a)*z)/2
    target = target .+ ((b-a)/2) .* normal_basis(dj*v,di*v,di,dj)
end
~~~

### 2.3 Turn the face integral into weights on the data

For the thin singular value decomposition $DH=U\Sigma V^T$, the least-squares fit gives $c=V\Sigma^{-1}U^T Dd$. Substituting this into $g^Tc$ groups everything that depends only on geometry into one vector $s$:

$$
g^Tc
= g^T V\Sigma^{-1}U^T Dd
= s^T d,\qquad
s=D U\Sigma^{-1}V^T g .
$$

The vector `basis_factors` contains $V^Tg$ divided componentwise by the singular values. The next line applies $U$ and then the diagonal weights $D$. Each entry of `s` now multiplies **one observation**. The code can evaluate the face flux as $\alpha\sum_k s_k d_k$ without forming polynomial coefficients during time stepping. Wall rows participate in the fit. Their observation is zero in this demo, so `conduction` skips their index `0` when it inserts the weights into the heat matrix. The left cell receives $+\alpha s_k$ and the right cell receives $-\alpha s_k$. [Stencil calculation](Reconstruction.jl) · [Flux assembly](HeatDiffusion.jl)

~~~julia
A = [weights[k]*rows[k][p] for k in eachindex(rows), p in 1:10]
F = svd(A)
basis_factors = (F.Vt * collect(target)) ./ F.S
s = weights .* (F.U * basis_factors)
~~~

**Check on an actual cut face.** On the demo's $48\times48$ grid, the right face of cell $(22,28)$ is open from $a=-0.5$ to $b\approx-0.247054$. Its stencil uses 11 cell averages and 6 wall-arc averages. To check the weights, take $\phi_9=\xi\eta^2$ as a test field and supply its own averages on all 17 rows, including the wall. Those data are exactly column 9 of $H$. Applying the computed weights gives $s^TH_{:,9}=0.03664030390314634$. Direct integration gives $(b^3-a^3)/3=0.03664030390314627$. This tests the integrated derivative before multiplying by $\alpha$. The same identity for all ten monomials is $H^Ts=g$, the polynomial reproduction check in `wls_stencil`.

### 2.4 Compute one face flux from a saved temperature field

For one face, the stencil is the pair `(ids, s)`. The entry `ids[k]` tells you **which temperature to read**, and `s[k]` tells you **what to multiply it by**. A positive ID selects a cell average. ID zero selects the prescribed relative wall temperature $u_w=0$. If the saved state contains cell heat contents $q_m$, first recover $\bar u_m=q_m/V_m$. The heat input rate to the left cell through this face, on the relative temperature scale, is

$$
F_{\mathrm{left},f}=\alpha\sum_{k:\,\mathrm{id}_k>0}
       s_k\,\frac{q_{\mathrm{id}_k}}{V_{\mathrm{id}_k}},
\qquad F_{\mathrm{right},f}=-F_{\mathrm{left},f}.
$$

Run this example in a Julia REPL from the UVA directory. It uses the right face of $(22,28)$ from Section 2.3 and the first saved solution at $t=0.25$.

~~~julia
include("hinged_disk/fixed_disk.jl")
grid, area, sol = fixed_disk()
y = first(sol.u)
u = y[eachindex(area)] ./ area
ids, s = HD.face_stencil(grid, 22, 28, 1, 0)
data = [id == 0 ? 0.0 : u[id] for id in ids]
F_left = HD.ALPHA * sum(s .* data)
F_right = -F_left
~~~

At $t=0.25$ this gives $F_{\mathrm{left},f}=-2.04766\times10^{-5}$ and $F_{\mathrm{right},f}=+2.04766\times10^{-5}$. Heat crosses this face from cell $(22,28)$ into cell $(23,28)$.

The weights already include integration over the open segment. To obtain the **face-averaged normal gradient**, divide `F_left` by $\alpha\ell$, where $\ell$ is the physical open length. To obtain this face's contribution to the **left cell's temperature rate**, divide `F_left` by the left cell area. In the time integrator, `conduction` stores $+\alpha s_k$ and $-\alpha s_k$ in the two cell rows once. Multiplying the assembled operator by the current stage state performs the same weighted sums for all faces. [Flux assembly and area scaling](HeatDiffusion.jl)

### 2.5 What order does cubic reconstruction give?

The reproduction check establishes exactness for every polynomial of total degree at most three. For a smooth temperature field on a well-conditioned stencil of diameter $O(h)$, the first omitted Taylor terms are quartic. They contribute $O(h^4)$ to a reconstructed temperature value. A physical normal derivative introduces a factor $1/h$, so the generic error in the **face-averaged diffusive flux** on an asymmetric cut face is $O(h^3)$ for fixed $\alpha$. For an open face of length $\ell$, the corresponding **integrated flux** error is $O(\ell h^3)$. On a symmetric interior stencil the quartic contribution can cancel, giving a fourth-order face derivative.

The convergence order of the disk temperature also depends on flux differences, the wall treatment and time integration. To measure it, compare the area-weighted temperature errors on successively finer grids at the same physical time, with time-step error small compared with spatial error. For context, a related embedded-boundary Poisson discretization reports different orders for truncation and solution errors. [Devendran et al. (2017)](https://escholarship.org/uc/item/9b97g2dg)

## 3. Wall flux and the small-cell time scale

At a circular boundary face, the wall value $u_w=0$ is prescribed. The reconstruction gives a mean outward normal derivative along the arc. The code corrects that derivative using the difference between the prescribed wall-to-cell temperature jump and the jump predicted by the polynomial. In physical coordinates, the wall contribution assembled by [heated_operator](HeatDiffusion.jl) is

$$
F_{iw}=\alpha\ell_w\left[
  \overline{\partial_n p}_w+
  \frac{(u_w-\bar u_i)-(\bar p_w-\bar p_i)}{d_i}
\right].
$$

Here $\ell_w$ is the arc length, $d_i$ is the radial distance from the cell centroid to the wall, and $\bar p_w$ and $\bar p_i$ are the polynomial averages over the arc and the cell, respectively. The correction vanishes when the reconstruction reproduces the wall-to-cell jump. The implementation uses local coordinates scaled by the grid spacing $h$, so its arc length and distance are both expressed in units of $h$.

The wall arc has its own stencil. In `wall_conduction`, `wls_stencil` returns weights for the polynomial terms in the wall formula above. With zero relative wall temperature, the code adds the direct cell term separately. The resulting wall input to cell $i$ is $\alpha[\sum_k s^{(w)}_k d_k-(\ell_w/d_i)\bar u_i]$. This contribution goes into the boundary cell's heat balance and the cumulative wall input. [Wall flux assembly](HeatDiffusion.jl)

To see what happens as a cell becomes small, imagine shrinking a roughly triangular cut cell while preserving its shape. If its characteristic length is $s$, its face lengths scale as $s$ and its area scales as $s^2$. For a given normal temperature gradient, one face contributes to the rate of change of the cell temperature in proportion to $\ell/V_i\sim 1/s$. For a local perturbation in the wall-to-cell jump, the coefficient in the wall correction scales as $\alpha\ell_w/(V_i d_i)\sim\alpha/s^2$ when $d_i$ also scales with $s$. These estimates describe individual terms. For a smooth temperature field, contributions from different faces can still cancel in the cell balance.

### Direct wall-gradient experiment

Setting `correct_wall_jump=false` uses $F_{iw}=\alpha\int_{\Gamma_i}\nabla p\cdot n\,ds$. This applies Eq. (3.5) of Overton-Katz, Gao et al. to the scalar diffusion problem using the existing disk fitting neighborhoods and distance weights. Prescribed wall averages still enter the least-squares fit. The default includes the jump correction. [Paper, §3.2.1](https://arxiv.org/pdf/2209.02840#page=7)

The table shows area-weighted RMS errors against the analytical **cell-average temperature** at $t=1$. Both runs used KenCarp4 with $\Delta t=1/128$. The $48^2$ row includes the default grid.

| Grid | With jump correction | Direct gradient only |
|---|---:|---:|
| $16^2$ | 4.063e-4 | 1.897e96 |
| $32^2$ | 2.371e-5 | 5.532e44 |
| $48^2$ | 5.055e-6 | 7.250e66 |
| $64^2$ | 1.890e-6 | 1.859e-6 |
| $128^2$ | 1.148e-7 | Newton convergence failure before $t=1$ |

Halving the time step gave a direct-gradient error of 9.677e66 on the $48^2$ grid and another solver failure on the $128^2$ grid. On $48^2$ the largest real part of an eigenvalue of the cell evolution matrix was +159.88 with the direct gradient and −1.123 with the correction. The cumulative wall-input state was excluded. The $64^2$ direct-gradient matrix also had a growing mode ($\lambda\approx+10525$). The two time steps tested happened to damp this mode, with one-step amplification factors −0.147 and −0.386 respectively.

A separate test supplied analytical cell averages directly to the wall stencil at $t=1$. Dividing each arc flux by its length and comparing with the analytical flux density gave arc-length-weighted RMS errors of 2.725e-4, 3.485e-5, 5.811e-6 and 7.414e-7 on grids of size 16, 32, 64 and 128. The finest pair gave order 2.97 for this local reconstruction. For the evolved temperature the corrected method gave order 4.04 on the same pair. The direct-gradient runs did not establish a temperature convergence order.

To repeat the finite $64^2$ comparison from the UVA directory:

~~~julia
include("hinged_disk/fixed_disk.jl")
fixed_disk(n=64, correct_wall_jump=true)
fixed_disk(n=64, correct_wall_jump=false)
~~~

## 4. From face fluxes to a single time integration

Assemble the face-flux coefficients into a matrix $K$ and let $M=\operatorname{diag}(V_i)$. The finite-volume equations are $M\dot{\bar u}=K\bar u$. The Julia code stores the relative heat content $q_i=V_i\bar u_i$ in each cell. Multiplication by $M^{-1}$ recovers the cell temperatures used by the flux operator, giving

$$
\dot q=K M^{-1}q,\qquad q_i(0)=-V_i .
$$

The last state component, $Q_w$, tracks cumulative heat input through the wall. It starts at zero and satisfies $\dot Q_w=\Delta T\sum_i F_{iw}$. The full state $y=(q,Q_w)$ then obeys the linear system $\dot y=Ay$, whose Jacobian is $A$.

The demo follows these steps in [fixed_disk.jl](fixed_disk.jl).

1. **cutcell_geometry** computes the fixed cell areas and the geometry of the cut cells and boundary arcs.
2. **heated_operator** assembles the sparse matrix $A$, including the final row that gives the wall input rate.
3. **ODEProblem** and **solve** integrate from $t=0$ to $t=1$ with the same $A$. Each of the five implicit stages of KenCarp4 solves a system of the form $(I-\tfrac14\Delta t A)Y=b$. The right-hand side $b$ changes between stages. Fixed geometry and a fixed step size give the same left-hand matrix throughout. Reuse of its LU factors depends on the solver implementation.

## 5. Running and checking the demo

Run the following command from the UVA directory.

~~~sh
julia hinged_disk/fixed_disk.jl
~~~

The default grid is $48\times48$ and the time step is $1/128$. The demo prints results at three times. The **analytical disk-mean temperature** comes from the radial Bessel-series solution for a disk with a constant wall temperature. The **RMS temperature error** compares the numerical and analytical averages over each control volume, weighting the squared errors by cell area. The **normalized heat-balance residual** compares the heat gained by the disk with the cumulative wall input:

$$
\frac{\sum_i V_i(\bar T_i-T_0)-Q_w}
     {\pi R^2\Delta T}.
$$

The temperature error measures solution accuracy. The balance residual measures how closely the discrete fluxes conserve heat. The radial solution and the quadrature used for its cell averages are implemented in [AnalyticalSolution.jl](AnalyticalSolution.jl).

In the default run, 341 cells have positive area. The smallest occupies 0.869% of a full grid square. At $t=1$, the numerical disk-mean temperature is 0.7745812 and the analytical value is 0.7745804. The area-weighted RMS temperature error is approximately $5.06\times10^{-6}$, and the normalized heat-balance residual is approximately $3.43\times10^{-15}$.

## 6. What happens if each arc is replaced by its chord?

We ran the fixed-disk heating problem with each pair of consecutive circle–grid intersections joined by a straight chord. Both runs used the same cubic reconstruction, prescribed wall temperature, KenCarp4 integrator and time step $\Delta t=1/128$. In the chord run, the wall condition was applied on the chord. Each cut cell used its polygonal area and volume moments, the chord's constant normal and length, and the perpendicular distance from the polygon centroid to the chord. The shared grid faces retained their original endpoints.

The reference in both runs was the analytical solution **on the true disk**. For each numerical cell we averaged that field over the region represented by the cell, including the polygonal cut cells in the chord run. The table gives the area-weighted RMS temperature error at $t=1$ and the observed order $p=\log_2(E_N/E_{2N})$.

| Grid | Circular arc error | Order | Chord error | Order |
|---|---:|---:|---:|---:|
| $16^2$ | $4.063\times10^{-4}$ | — | $6.554\times10^{-3}$ | — |
| $32^2$ | $2.371\times10^{-5}$ | 4.10 | $1.683\times10^{-3}$ | 1.96 |
| $64^2$ | $1.890\times10^{-6}$ | 3.65 | $4.424\times10^{-4}$ | 1.93 |
| $128^2$ | $1.148\times10^{-7}$ | 4.04 | $1.131\times10^{-4}$ | 1.97 |

At $t=0.25$ and $0.5$, the finest-grid pair gave chord orders of 1.95 and 1.96, and arc orders of 4.19 and 4.02. Halving the time step on the $128^2$ grid changed the solution by less than 0.2% of the corresponding RMS error for every geometry and output time.

The chord run converged to the circular-disk solution at about second order. For chord length $\ell$, the maximum inward displacement of the wall is $R-\sqrt{R^2-\ell^2/4}=\ell^2/(8R)+O(\ell^4/R^3)$. Where the exact temperature has a nonzero wall-normal derivative, imposing the wall temperature at that displaced location introduces a temperature discrepancy of the same order.

