# C02 deterministic structural contact inputs

The `b_plate_2x2` and `b_plate_4x4` decks compare the elastic
clamped plate at two spatial discretizations with production contact
quadrature. The seven `c_*` decks supply identical targets to the
standard and guarded lifecycle probes.

Run the standalone `MainKratos.py` from its deck directory for the
ordinary structural analysis. Use the C02 runner for the native
rejection contrast. It applies the one-iteration budget from the
fixture only at the attempted step and archives the actual statuses.
[Reproduction commands](../../../results/contact_qualification/REPRODUCE.md)
