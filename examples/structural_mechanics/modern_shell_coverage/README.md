# Modern shell rigid motion and covariance

`rigid_motion.json` supplies the prescribed histories to [rotation.py](../../../scripts/task06a1/rotation.py). The driver creates one 10 mm CSDSG3 triangle or MITC4 square, with a 2 mm section and five thickness points. It prescribes all six DOFs at each node and uses the Structural Mechanics static scheme and Newton–Raphson strategy. It also runs the rotation-constrained diagnostics, a subdivision series and the covariance pairs. The rotation angle deck is in radians and the translations are in mm.

Run the supplement with the pinned Release install using the [reproduction commands](../../../results/modern_shell_integration/coverage_closure/reproduction_commands.txt).
