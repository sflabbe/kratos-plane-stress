# Stabilize exact mortar segmentation in relative coordinates

Some valid TRI3 and QUAD4 interfaces lose overlap when projected vertices differ by roundoff or when the clipping determinant treats parallel edges as crossing. A common translation can amplify both problems. The production patch contains two commits.

- Use the projected edge lengths to scale the duplicate-distance and determinant tests. Perform projection, clipping and recovery of slave-local coordinates in a relative frame. Keep the existing fan, belonging codes and dimensionless segment endpoint slack.
- Verify that a projected QUAD4 inside result maps back to the tested point. A failed inverse iteration can return an inside-looking point and cause the fan to discard a valid overlap.

Submit the commits together. The first commit alone passes the planar sweeps and fails the curved inverse regression plus three existing QUAD4 checks. The second commit restores those checks. Both commits together pass 24 Core Python exact-integration tests, 408 archived and 748 extended configurations, and 102 combined-rotation/translation configurations with both belonging specializations and integration orders 1, 2 and 4.

The mixed QUAD4/TRI3 mapper's historical X/Y displacement reference at node 744 reflects the stock under-integration of two pairs. Independent order-2 integration of the complete incident operator row reproduces the patched final update. A separate proposal updates those two fixture values. The eight mapper tests pass with the proposal at the existing tolerances.

The patch applies to master revision `b4e99e6f17599fe48ce0da10ae29be21477cab11`. Numerical verification was performed on the pinned GCC Release build. The skinny-cell Heron Jacobian is a separate issue.
