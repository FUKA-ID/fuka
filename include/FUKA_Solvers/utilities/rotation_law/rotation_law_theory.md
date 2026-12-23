\page rotationlawtheory Differential rotation laws
# Differential rotation laws of NS_isotropic and NS_XCTS

Both isolated neutron star solvers fix a differentially rotating star by its mass, the axis ratio of its surface and a
rotation law. The laws live in `rotation_law.hpp`, shared by the two solvers. Units: G = c = 1.

Equations cite an arXiv ID and equation number, or are marked "derived" and derived here.

## 1. Rotation law and first integral

- The flow is circular, `u^alpha = u^t (t^alpha + Omega phi^alpha)`. The specific angular momentum is `j = u^t u_phi`
  (arXiv:1709.02643, text of eq. (2)).
- The Euler equation is integrable if `j` and `Omega` are functions of each other. Its first integral is

      h / u^t exp(int j dOmega) = const                                   arXiv:1709.02643 eq. (3)
      int j dOmega = int j (dOmega / dj) dj                               arXiv:1709.02643 eq. (7)

- With the log-enthalpy `H = ln h`, the lapse `N`, the Lorentz factor `W` and `u^t = W / N`:

      H + ln N - ln W + int j dOmega = const                              derived: logarithm of eq. (3)

  This is `firstint` in the solvers. `Omega = Omega(j)` is solved as a second equation for the field `Omega`.
- `j` in the metric variables: `W^2 / N B^2 r^2 sin^2(theta) (Omega - omega) / N` in quasi-isotropic coordinates
  (NS_isotropic, arXiv:2601.05176 eq. (43)); `P^4 W^2 / N f_ij U^i m^j`, `U^i = (beta^i + Omega m^i) / N`, in the conformally flat XCTS form
  (NS_XCTS, arXiv:2601.05176 eq. (44)).

## 2. The j-constant law `keh`

    Omega = Omega_c - j / A^2                                             arXiv:2601.05176 eq. (46)
    int j dOmega = -j^2 / (2 A^2)                                         arXiv:2601.05176 eq. (47)

Fixed: `A_ratio = A / R_eq`. Unknowns: `Omega_c`, `A`, `R_eq`.

## 3. The law `uryu8`

    Omega = Omega_c [1 + (j / (B^2 Omega_c))^p] / [1 + (j / (A^2 Omega_c))^(p+q)]        arXiv:1709.02643 eq. (8)

- `Omega` rises from `Omega_c` on the axis to a maximum inside the star and falls towards the equator, as in the
  remnants of binary neutron star mergers. `p` controls the rise next to the axis. `q` controls the envelope; `q = 3`
  is Keplerian in the Newtonian limit (arXiv:1709.02643, text of eq. (9)). The paper uses (p, q) = (1, 3) and (2, 3).
- `A` and `B` are fixed by the ratios `lambda1 = Omega_max / Omega_c` and `lambda2 = Omega_eq / Omega_c`
  (arXiv:1709.02643, text of eq. (9)).

### 3.1 The ratios fix two pure numbers (derived)

With `x = j / (A^2 Omega_c)` and `beta = (A^2 / B^2)^p`, eq. (8) is `Omega = Omega_c F(x)`,

    F(x) = (1 + beta x^p) / (1 + x^(p+q)),
    F'(x) = [beta p x^(p-1) - F (p+q) x^(p+q-1)] / (1 + x^(p+q)).

`F'(x_max) = 0` gives `F(x_max) = beta p / ((p+q) x_max^q)`. Setting it to `lambda1` gives
`beta = lambda1 (p+q) / p x_max^q`, and inserting this in `F(x_max) = lambda1`

    x_max^(p+q) = p (lambda1 - 1) / (q lambda1).

`F` falls monotonically beyond `x_max`, therefore `F(x_eq) = lambda2` has exactly one root `x_eq >= x_max` for
`0 < lambda2 <= lambda1`. It is found by bisection (`make_uryu8_profile`). So `beta` and `x_eq` depend only on
(p, q, lambda1, lambda2), not on the star.

| p | q | lambda1 | lambda2 | beta | x_eq |
|---|---|---|---|---|---|
| 1 | 3 | 2 | 0.5 | 2.086779 | 1.683074 |
| 2 | 3 | 2 | 0.5 | 2.586409 | 1.764531 |

### 3.2 One unknown instead of A and B (derived)

`j` is largest at the equator of the surface, `j_eq`, for stars with `j` increasing outwards. With `s = j / j_eq`:

    Omega = Omega_c F(x_eq s),    A^2 = j_eq / (x_eq Omega_c),    B^2 = A^2 beta^(-1/p).

- Unknowns: `Omega_c`, `j_eq`, `R_eq`. The closing equation of `j_eq` is `s = 1` at the equator of the surface.
- The maximum of `Omega` never has to be located on the grid: `s` takes every value between 0 and 1 in the star, so the
  maximum is `lambda1 Omega_c` at `s = x_max / x_eq`.
- `lambda1 = lambda2 = 1` gives `beta = x_eq = 0`: uniform rotation, exactly. `lambda1 = 1` gives `beta = 0`, the
  monotonic law `Omega_c / (1 + x^(p+q))` (infinite `B`).

## 4. First integral of `uryu8` (derived)

Integrating by parts, `int_0^j j' dOmega = j Omega - int_0^j Omega dj'`. In the scaled variables

    int j dOmega = Omega_c j_eq G(s),    G(s) = s F(x_eq s) - I(x_eq s) / x_eq,    I(x) = int_0^x F(x') dx',

with `G'(s) = s d/ds F(x_eq s)`; the Newton steps use this derivative.

### 4.1 Closed form for integer p and q (derived)

With `n = p + q` the poles of `F` are the simple roots `x_k = exp(i pi (2k + 1) / n)`, `k = 0 ... n-1`, of `x^n = -1`.
The residue is `(1 + beta x_k^p) / (n x_k^(n-1)) = -(x_k + beta x_k^(p+1)) / n`. As `p < n`, `F` is the sum of its
partial fractions, and

    I(x) = -sum_k (x_k + beta x_k^(p+1)) / n ln(1 - x / x_k).

No root lies on the positive real axis, so the principal logarithm is continuous for `x >= 0`. For (1, 3) the sum equals

    I(x) = [atan(sqrt2 x + 1) + atan(sqrt2 x - 1)] / (2 sqrt2) + ln[(x^2 + sqrt2 x + 1) / (x^2 - sqrt2 x + 1)] / (4 sqrt2)
           + beta / 2 atan(x^2).

`p` and `q` must be integers: `x^p` with a non-integer `p` is not smooth on the axis, where `j ~ r^2 sin^2(theta)`, and
the spectral expansion would lose its convergence.

### 4.2 Resolution and existence (derived)

`Omega` varies on the scale of `j`, not of the star: for (p, q, lambda1, lambda2) = (1, 3, 2, 0.5) its maximum lies at
about a quarter of the equatorial radius from the axis. At constant `r` this is a narrow feature in `theta`, and the
angular order sets the accuracy.

**Decay of the angular spectrum.** In the Newtonian limit (`j = varpi^2 Omega`) at the radius of the equator, the law reads

    sin^2(theta) = x / (K F(x)) = x (1 + x^(p+q)) / (K (1 + beta x^p)),    K = x_eq / lambda2.

Its solution `x(theta)` has branch points where `d sin^2(theta) / dx = 0`. With `c = cos(2 theta) = 1 - 2 sin^2(theta)` at a
branch point, the coefficient of `cos(2 n theta)` falls as `rho^-n`, `rho = |c + sqrt(c^2 - 1)| > 1` for the branch point
with the smallest `rho`. For the KEH law with `A = A_ratio` times the equatorial radius, the singularity is the pole
`sin^2(theta) = -A_ratio^2`.

| law | rho | | law | rho |
|---|---|---|---|---|
| uryu8 (1, 3, 1.25, 0.875) | 1.50 | | KEH, A_ratio 1 | 5.83 |
| uryu8 (1, 3, 1.5, 0.75) | 1.26 | | KEH, A_ratio 0.5 | 2.62 |
| uryu8 (1, 3, 2, 0.5) | 1.11 | | KEH, A_ratio 0.35 | 1.99 |
| uryu8 (2, 3, 2, 0.5) | 1.03 | | | |

**Sign of the coefficients.** The branch points of uryu8 are complex pairs, so that the coefficients oscillate,
`rho^-n cos(a n + b)` with `a = arg(c + sqrt(c^2 - 1))`, 0.9 for (1, 3, 1.5, 0.75). An error can therefore be accidentally
small at one order and not fall between the next two: a single pair of resolutions shows neither convergence nor a stall.

**Constraints need more points than Omega.** They contain second derivatives, which on the axis weight mode `n` by about
`n^2`. The largest relative violation lies on the axis, in the star and in the vacuum outside. Measured with NS_DIFFROT
(Gamma = 2, M_ADM 1.4, R_ratio 0.6, fixed radial orders), relative rms of the momentum constraint outside the surface:

| N_theta | (1.5, 0.75) | (1.25, 0.875) | KEH, A_ratio 0.35 | KEH, A_ratio 1 |
|---|---|---|---|---|
| 9 | 9.7e-3 | 3.6e-3 | 7.2e-3 | 5.3e-6 |
| 11 | 7.6e-4 | 2.3e-3 | 2.3e-3 | 1.2e-6 |
| 13 | 4.4e-3 | 1.2e-3 | 7.3e-4 | 3.6e-7 |
| 17 | 5.6e-3 | 2.3e-4 | 4.6e-4 | |
| 21 | 1.6e-3 | 1.1e-6 | 7.2e-5 | |
| 25 | 6.5e-4 | 1.8e-5 | | |

**Existence.** For a given metric, `Omega(j)` and `j(Omega)` define a smooth `Omega(r, theta)` only while

    1 - (d ln F / d ln x) (d ln j / d ln Omega) > 0,    d ln j / d ln Omega = Omega / (Omega - omega) (1 + U^2) / (1 - U^2)

(`omega`: frame dragging, `U`: velocity of the fluid measured by the Eulerian observer; from `j` of §1 in quasi-isotropic
coordinates). `d ln F / d ln x` reaches 0.36 for (1, 3, 2, 0.5) and 0.64 for (2, 3, 2, 0.5). Frame dragging amplifies it, so
steep profiles with p = 2 come close to the limit in compact stars although they are regular in the Newtonian limit.

## 5. Axis ratio (derived)

Both laws close the system with the coordinate radii of the surface, `r = R_eq` at the equator and
`r = R_ratio R_eq` at the pole.

## 6. Bibliography

- arXiv:1709.02643: K. Uryu, A. Tsokaros, L. Baiotti, F. Galeazzi, K. Taniguchi, S. Yoshida, "Modeling differential
  rotations of compact stars in equilibriums".
- arXiv:2601.05176: S. D. Tootle, T. Pierre Jacques, M. Cassing, "A new code for computing differentially rotating
  neutron stars" (the j-constant law and `j` in the variables of both solvers).
