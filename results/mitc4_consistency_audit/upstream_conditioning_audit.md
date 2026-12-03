# Kratos enhanced inversion across revisions

| Revision | Actual path in `ComputeModfiedTangentAndResidual` | Numerical guard and propagation |
|---|---|---|
| v10.4.3 | Copy 5×5 H, pivoted uBLAS `lu_factorize`, substitute against identity into `Hinv` | Ignores factorization return status. Any library check or later failure is incidental. No element-level rank, condition or backward-error policy |
| v10.4.4 | Copy entries to dynamic `DenseMatrix<double>` for uBLAS LU, substitute against identity into a dynamic matrix, then assign to storage | Same. The backend adaptation does not test the pivots beyond the LU machinery and does not check the inverse or the solve products |
| Master | Same v10.4.4 implementation | Same |

All versions use the explicit inverse for the Schur products and the subsequent enhanced callback. The separate `InvertMatrix3` call transforms the enhanced interpolation using reference geometry. It addresses a different matrix. There is no deliberate correction, rank reduction, fallback, or enhanced failure signal to the strategy in these paths. A tiny pivot can coexist with a finite but inaccurate inverse. A tiny enhanced residual alone says little about accuracy of the coupling solves. The archived limit exhibits both properties. [Exact changes and source URLs](kratos_revision_inventory.json) · [Conditioning evidence](enhanced_rank_diagnostics.csv)
