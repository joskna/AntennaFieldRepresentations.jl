# DirectTransmitMaps
The `DirectTransmitMap` type calculates the transmission between an `AntennaFieldRepresentation{Radiated}` and an `IrregularFieldSampling` by direct evaluation of the field at each probe position.
It is created by `TransmitMap` for a `SphericalWaveExpansion{Radiated}` or a `PlaneWaveExpansion{Radiated}` and an `IrregularFieldSampling`.
It can also be constructed directly for any other `AntennaFieldRepresentation{Radiated}` (e.g., a `DipoleArray` as exact reference including near-field interactions) via
```julia
DirectTransmitMap(aut_field::AntennaFieldRepresentation{Radiated}, fieldsampling::IrregularFieldSampling)
```

For each of the ``M`` samples of the `IrregularFieldSampling`, the probe antenna is rotated by the respective Euler angles (once, during construction) and the probe output is computed by
```julia
transmit(aut_field, rotatedprobe, position)
```
The probe antennas must therefore be of a type for which this pointwise `transmit` method is available (currently `ProbeAntenna`s based on a `DipoleArray`).

The forward product requires ``M`` pointwise transmission evaluations. The `adjoint` and `transpose` products use the dense ``M \times N`` matrix of the map, which is assembled on first use of `adjoint` or `transpose` (i.e., ``N`` forward products with ``N \cdot M`` pointwise transmission evaluations in total) and cached afterwards.
The `DirectTransmitMap` is therefore intended for moderate numbers of coefficients ``N`` and samples ``M``.
No inverse is available.

!!! note
    The field of a `PlaneWaveExpansion{Radiated}` at a point is evaluated with a plane wave translation operator whose order is the `equivalentorder` of the `PlaneWaveExpansion`.
    For accurate results, the `SphereSamplingStrategy` of the `PlaneWaveExpansion` should be oversampled by at least one order with respect to the mode content of the field.
---
