
# [Series for Spheres](@id sphereSeries)

The fields of the spheres are evaluated as series in the spherical wave functions, the Mie series [jinTheoryComputationElectromagnetic2015, bowmanElectromagneticAcousticScattering1970](@cite). Each term of degree ``n`` combines a coefficient of the incident field, a scattering coefficient, which depends on the sphere but not on the excitation, a spherical Bessel or Hankel function of the radial coordinate, and Legendre functions of the angles. The series of the electromagnetic and of the acoustic spheres are discussed below, as well as how they are evaluated.

Two excitations require no series: the field of a [uniform static field](@ref uniformEx) is given in closed form, and a [spherical mode](@ref modesAPI) excites a single term.


---
## [Symmetry](@id sphereSymmetry)

Each series is formulated in a frame in which the excitation is as symmetric as possible:

- **Electromagnetic.** The plane wave travels along ``\hat{\bm e}_z`` with polarization ``\hat{\bm e}_x``; the dipoles and ring currents are oriented along the ``z``-axis. An excitation of arbitrary orientation is related to this frame by a rotation of the locations and of the fields, see [Rotations](@ref rotationDetails).
- **Acoustic.** The scattered pressure depends only on the angle between the observation direction and the symmetry axis of the excitation, which is the direction of incidence of a plane wave and the line from the center of the sphere to a monopole. The series is a sum over Legendre polynomials of the cosine of this angle, so that no rotation is needed.


---
## [Electromagnetic Spheres](@id emSphereSeries)

The series of the PEC and the dielectric sphere follow [jinTheoryComputationElectromagnetic2015](@cite): pp. 347ff for the plane wave, pp. 368ff for the ring currents, and a generalization of the analysis on pp. 374ff for the dipoles. The magnetic dipole and ring current follow from the electric ones by the [duality relations](@ref dualityRelations). Each series is formulated in the frame described under [Symmetry](@ref sphereSymmetry).

#### Spherical Modes

A spherical mode, see its [definition](@ref modesDefinition), is scattered by a PEC sphere as a single mode. Matching incoming and outgoing waves to fulfill the boundary condition ``\bm e_\mathrm{tan} = \bm 0`` yields the scattering coefficients
```math
\xi_\mathrm{TE} = -\cfrac{\mathrm{H}^{(2)}_{n + 0.5}(k a)}{\mathrm{H}^{(1)}_{n + 0.5}(k a)}
```
and
```math
\xi_\mathrm{TM} = -\cfrac{\mathrm{H}'^{(2)}_{n + 0.5}(k a)}{\mathrm{H}'^{(1)}_{n + 0.5}(k a)}
```
where ``\mathrm{H}^{(\nu)}_{n}(x)`` denotes the Hankel function of ``\nu``-th kind and ``n``-th order.

The scattered fields ``\bm e^\mathrm{sc}`` are then given by
```math
\bm e_\mathrm{TE}^\mathrm{sc} = \xi_\mathrm{TE} k \sqrt{Z_\mathrm{F}} \bm{f}_{1mn}^{(2)}
```
and
```math
\bm e_\mathrm{TM}^\mathrm{sc} = \xi_\mathrm{TM} k \sqrt{Z_\mathrm{F}} \bm{f}_{2mn}^{(2)} \,.
```

#### [Layered Dielectric Sphere](@id layeredSphereSeries)

For the plane wave, the fields of the [layered dielectric sphere](@ref mlDielecAPI) are computed with rescaled quantities [guoInternalExternalfieldsMultilayered2020](@cite). Let ``a_1 < \dots < a_N`` be the radii, ``k_i`` the wavenumber in the layer ``i``, and ``k`` that of the background. In terms of the Riccati-Bessel functions ``\hat J_n(x) = x \, j_n(x)`` and ``\hat H_n^{(2)}(x) = x \, h_n^{(2)}(x)``, the radial function of each degree and polarization (TM or TE) is
```math
U_n(k_i r) = c_{i,n} \cfrac{\hat J_n(k_i r)}{\hat J_n(k_i a_i)} + a_{i,n} \cfrac{\hat H_n^{(2)}(k_i r)}{\hat H_n^{(2)}(k_i a_{i-1})}
```
in the layer ``i``, with ``a_{1,n} = 0`` in the core. The scattered field outside the sphere has the radial function ``s_n \hat H_n^{(2)}(k r) / \hat H_n^{(2)}(k a_N)``. The ratios are computed from logarithmic derivatives. Very large or small values of the Bessel and Hankel functions therefore cancel before they exceed the range of the floating-point numbers.

With the derivative ``U_n'`` taken with respect to ``k_i r``, the continuity of the tangential fields requires that ``U_n / \mu_i`` (TM) or ``U_n / \varepsilon_i`` (TE), as well as ``U_n' / k_i``, are continuous at every interface. The coefficients are found in three steps:

1. Going outward from the core, the logarithmic derivative ``U_n' / U_n`` is carried across each layer.
2. At ``r = a_N``, it is matched to the incident and the scattered field.
3. Going inward, the coefficients of all layers are computed.

They are computed once for all locations. As for the dielectric sphere, the scattered field inside the sphere is the total field minus the incident one.

!!! note
    The plane-wave excitation of a [layered sphere with a PEC core](@ref mlDielecPecAPI) is not implemented (so far).


---
## [Acoustic Spheres](@id acSphereSeries)

The series of the [sound-hard and sound-soft spheres](@ref acScattererAPI) follow [bowmanElectromagneticAcousticScattering1970](@cite). In contrast to the electromagnetic case they start at ``n=0``: the monopole term contributes and dominates the low-frequency limit.

#### Plane Wave

Expanding the incident pressure in the spherical waves about the center of the sphere,
```math
p_\mathrm{PW}(\bm r) = a \sum_{n=0}^\infty (2n+1) (-\mathrm{j})^n j_n(k r) P_n(\cos \vartheta) \,,
```
where ``\vartheta`` is measured from the direction of incidence ``\hat{\bm d}`` and ``P_n`` denotes the Legendre polynomials, the scattered pressure follows as
```math
p^\mathrm{sc}(\bm r) = a \sum_{n=0}^\infty (2n+1) (-\mathrm{j})^n b_n h_n^{(2)}(k r) P_n(\cos \vartheta) \,.
```
Applying the boundary condition term by term yields the scattering coefficients
```math
b_n = -\cfrac{j_n^\prime(k r_\mathrm{s})}{h_n^{(2)\prime}(k r_\mathrm{s})}
\qquad \text{and} \qquad
b_n = -\cfrac{j_n(k r_\mathrm{s})}{h_n^{(2)}(k r_\mathrm{s})}
```
for a sound-hard and a sound-soft sphere of radius ``r_\mathrm{s}``, respectively: on a sound-hard surface the normal velocity, and hence the radial derivative of the total pressure, vanishes, whereas on a sound-soft (pressure release) surface the total pressure vanishes [bowmanElectromagneticAcousticScattering1970](@cite).

The far field is defined as
```math
p^\mathrm{sc}_\infty(\hat{\bm r}) = \lim_{r \rightarrow \infty} r \, \mathrm{e}^{\mathrm{j} k r} p^\mathrm{sc}(\bm r)
                                  = \cfrac{\mathrm{j} a}{k} \sum_{n=0}^\infty (2n+1) b_n P_n(\cos \vartheta) \,,
```
that is, the factor ``\mathrm{e}^{-\mathrm{j} k r} / r`` is omitted, as for the electromagnetic excitations. Note that the order-dependent factors cancel, since ``(-\mathrm{j})^n \mathrm{j}^{n+1} = \mathrm{j}`` holds for every ``n``.

#### Monopole

The addition theorem of the free-space Green's function,
```math
\cfrac{\mathrm{e}^{-\mathrm{j} k |\bm r - \bm r_0|}}{4 \pi |\bm r - \bm r_0|}
    = \cfrac{-\mathrm{j} k}{4 \pi} \sum_{n=0}^\infty (2n+1) j_n(k r_<) h_n^{(2)}(k r_>) P_n(\cos \vartheta) \,,
```
with ``r_< = \min(r, r_0)``, ``r_> = \max(r, r_0)``, ``r_0 = |\bm r_0|``, the Legendre polynomials ``P_n`` and ``\vartheta`` measured from the direction ``\hat{\bm r}_0`` towards the monopole, expands the incident pressure in the spherical waves about the center of the sphere. Since the monopole lies outside the sphere, ``r_> = r_0`` holds on its surface, where the boundary condition is imposed. The scattered pressure therefore reads
```math
p^\mathrm{sc}(\bm r) = \cfrac{-\mathrm{j} k a}{4 \pi} \sum_{n=0}^\infty (2n+1) h_n^{(2)}(k r_0) \, b_n \, h_n^{(2)}(k r) P_n(\cos \vartheta)
```
with the very same scattering coefficients ``b_n`` as for the plane wave. Applying the boundary condition term by term leaves the radial structure of the series untouched, hence the scattering coefficients do not depend on the excitation; only the coefficients of the incident expansion do.

!!! tip
    The series converges like ``(r_\mathrm{s}^2 / (r_0 r))^n``. A monopole very close to the surface therefore requires many terms, which may exceed the numerical range of the spherical Hankel functions before the series converges; a message is printed should this happen.

#### Neumann Trace

For a normal ``\hat{\bm n} \neq \hat{\bm r}`` the Neumann trace of the scattered field picks up the tangential part of the gradient as well:
```math
\hat{\bm n} \cdot \nabla p^\mathrm{sc} = (\hat{\bm n} \cdot \hat{\bm r}) \cfrac{\partial p^\mathrm{sc}}{\partial r}
    + (\hat{\bm n} \cdot \hat{\bm \vartheta}) \cfrac{1}{r} \cfrac{\partial p^\mathrm{sc}}{\partial \vartheta} \,.
```
Both contributions are included, so that providing normals is supported here as well.


---
## Special Functions

The spherical Bessel and Hankel functions are obtained from the cylindrical ones of half-integer order,
```math
j_n(x) = \sqrt{\cfrac{\pi}{2x}} \, J_{n + 1/2}(x) \,, \qquad
h^{(2)}_n(x) = \sqrt{\cfrac{\pi}{2x}} \, H^{(2)}_{n + 1/2}(x) \,,
```
which are provided by [SpecialFunctions.jl](https://github.com/JuliaMath/SpecialFunctions.jl). Their derivatives, and those of the Riccati-Bessel functions ``x j_n(x)`` and ``x h^{(2)}_n(x)``, follow from recurrence relations in the order. The Legendre functions are computed by their three-term recurrence in the degree, or by [LegendrePolynomials.jl](https://github.com/jishnub/LegendrePolynomials.jl).


---
## Truncation

In contrast to the [spheroidal series](@ref ACspheroidAccuracy), whose truncation is fixed before any field is evaluated, the series of the spheres, except for the layered one, are summed at each location until they have converged: terms are added until the relative contribution of the last one drops below the `relativeAccuracy` of [`Parameter`](@ref), which defaults to ``10^{-12}``, but at least ten terms are taken. The number of terms thus adapts by itself to the size of the sphere and to the distance of the location.

!!! note
    The `nmax` of [`Parameter`](@ref) has no effect on these series. It fixes the truncation of the spheroidal series and of the layered sphere.

For the plane-wave excitation of the [layered dielectric sphere](@ref layeredSphereSeries), the number of degrees is fixed before any field is evaluated. By default, it is
```math
n_\mathrm{max} = \left\lceil x + 11 x^{1/3} + 1 \right\rceil + 15 \,,
```
where ``x`` is the largest of ``|k a_N|``, all ``|k_i a_i|``, and, for ``i > 1``, all ``|k_i a_{i-1}|``. This choice does not depend on the `relativeAccuracy`. A given `nmax` has to be at least 1 and is used as it is:
```julia
E = field(sp, ex, ElectricField(point_cart); parameter=Parameter(80, 1e-12))   # exactly 80 degrees
```
In this case, a message is printed if the last two degrees are not negligible compared with the `relativeAccuracy`.

!!! warning
    The message is only an indication. Narrow resonances can occur at higher degrees even if the last computed ones are negligible. To check a result, compare it with one obtained with a larger `nmax`.

A term of one parity may vanish identically, e.g., a Legendre polynomial of odd degree in the plane perpendicular to the symmetry axis. Such a term must not be mistaken for convergence: depending on the series, the relative contribution is therefore measured only for the terms which do not vanish, or only for every second degree.


---
## Large Degrees and the Static Limit

For a small argument the spherical Hankel functions grow rapidly with the degree, roughly like ``(2n-1)!! / x^{n+1}``, while the scattering coefficients decay accordingly, so that their products stay small. At low frequencies, or for a large number of terms, the Hankel functions alone may exceed the range of the floating-point numbers before the series has converged. The summation then stops with the terms computed so far: the acoustic series print a message (`did not converge: n=…`) when this happens, the electromagnetic ones stop silently. This does not apply to the plane-wave excitation of the [layered dielectric sphere](@ref layeredSphereSeries), which uses rescaled quantities.

In the cases checked, the series remain accurate down to the static limit. For instance, at ``ka \approx 6 \cdot 10^{-8}`` the scattered pressure of a sound-soft sphere equals ``-a / r`` times the incident one to all printed digits, and the scattered electric field of a PEC sphere at a frequency of ``1\,\mathrm{mHz}`` is that of the induced static dipole.


---
## Validation

The series are checked by the [tests](@ref tests) of the package: the time-harmonic electromagnetic solutions against boundary element solutions computed by [BEAST](https://github.com/krcools/BEAST.jl), and the acoustic ones by their boundary conditions, the reciprocity of source and observation point, the far-field limit, and their limiting cases, such as a distant monopole approaching a plane wave. The layered sphere is checked against the homogeneous dielectric sphere, by the continuity conditions at its interfaces, and by adding interfaces between identical materials. Further tests cover vanishing material contrast, the field at the origin and near the poles, and negative permittivities.
