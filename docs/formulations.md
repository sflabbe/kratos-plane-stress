# Constitutive formulations

## Shared convention

Small-strain plane stress: `e = [exx, eyy, gamma_xy]`, `s = [sxx, syy, tau_xy]`; gamma_xy is twice tensor shear strain. Stress units follow E and yield stress; example units are N-mm-MPa. Both J2 variants use associated flow and the von Mises surface `q = sqrt(sxx^2 - sxx*syy + syy^2 + 3*tau_xy^2)`.

## J2 with 3D radial return

Internally store a 3D symmetric tensor. Backward-Euler integration uses a 3D elastic predictor and radial return, with a scalar solve for out-of-plane strain that enforces sigma_zz = 0. Linear isotropic hardening: yield threshold `fy + H*alpha`, where alpha is accumulated equivalent plastic strain. The implementation uses safeguarded local iterations, bracketing and recursive substepping when needed. The tangent is condensed to plane stress and may use a numerical fallback on difficult paths. The original diagnostics remain accessible through `SHELL_CL_*` variables. Do not assume a fallback tangent is always symmetric or an exact derivative of every substepped path.

## Projected J2 (perfect plasticity)

The direct projected return exploits the plane-stress yield surface and diagonal modal stiffnesses. In coordinates `m=(sxx+syy)/2`, `d=(sxx-syy)/2`, `t=tau_xy`, q squared is `m^2+3*d^2+3*t^2`. The scalar consistency root is monotone and convex over the admissible bracket. The implementation uses an analytic lower bound, Newton iterations and a consistent tangent, without a nested epsilon_zz solve. This law has no hardening implementation. Do not set hardening parameters expecting an effect.

## Normal elastic no-tension (NENT)

Let e1 <= e2 be principal in-plane strains, P1/P2 their spectral projectors. For the conventional positive-tension sign:

- Slack: e1 >= 0, stress = 0, tangent = 0.
- Compression: e1 < 0 and E/(1-nu^2)*(e2+nu*e1) <= 0, ordinary plane-stress elasticity.
- Open: otherwise, stress = E*e1*P1; the tangent includes the derivative of P1.

Branch boundaries are nonsmooth; use one-sided interpretation there. This is a complementarity-based ideal model, not clipping of the elastic trial stress. No artificial tensile regularization is included. References: G. Del Piero, *Constitutive equation and compatibility of the external loads for linear elastic masonry-like materials*, DOI 10.1007/BF01559418; M. Angelillo et al., *A numerical model for masonry-like structures*, DOI 10.2140/jomms.2010.5.583.

## Shell coupling

The laws are three-component inner material laws, not six/eight-component generalized shell section laws. Use native thin TRI3 integration directly, or upstream `ThicknessIntegratedIsotropicConstitutiveLaw` with a sub-property for MITC4. The example uses a single uniform layer. Through-thickness state aggregation is defined by the upstream wrapper; thickness averages must not be interpreted as peak surface values. No modifications to shell elements or contact are included.
