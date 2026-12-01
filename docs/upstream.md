# Upstream review plan

The external application is a reviewable staging unit, not a proposed permanent new Kratos application. The likely home for the C++ laws is `applications/ConstitutiveLawsApplication`, which already owns general material laws. Review exact target-branch conventions with maintainers before changing existing registrations.

Suggested review sequence:

1. Clear distribution rights and agree on attribution/license. Compare against existing upstream plane-stress J2 and unilateral laws to justify the incremental value; do not claim upstream has no J2 model.
2. Reproduce the pinned source build, run native tests and archive exact compiler, Python, Kratos commit and output. Run baseline upstream tests as well.
3. Split independent PRs: NENT first, projected perfect-plastic J2 second, general constrained J2 third. Consider merging the J2 interfaces only after reviewer input; retain separate algorithms until equivalence is demonstrated over realistic paths.
4. Move law source files into the appropriate existing constitutive-law folders; add CMake sources, application registrations, serializers, and Python bindings to existing infrastructure. Replace `SHELL_CL_*` variables with upstream equivalents only where semantics/types match. In particular distinguish six-component tensor plastic strain from public engineering strain; do not silently alias variables.
5. Keep deterministic mechanics diagnostics; assess wall-time counters and other product-derived instrumentation for removal or test-only placement. Confirm reset, clone independence, serialization/restart, initial strain/stress handling, tangent, validity checks and thread safety.
6. Port native unit tests to Kratos test conventions (prefer C++ for constitutive-law invariants). Add shell integration tests in StructuralMechanicsApplication and only minimal runnable examples in the Examples repository if requested by maintainers. Add bending, through-thickness plasticity and unloading, rotation/objectivity within small-strain limits, nonproportional histories, difficult Poisson ratios, and unsupported-use checks.
7. Rebase onto the actual PR target branch and re-run all tests. The baseline v10.4.3 is not assumed to be the latest release.

References: https://github.com/KratosMultiphysics/Kratos ; https://github.com/KratosMultiphysics/Examples ; https://github.com/KratosMultiphysics/Kratos/wiki/How-to-use-the-Constitutive-Law-class
