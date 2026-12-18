# matlab_antenna_patterns

DRAFT//PRE-DECISIONAL. Antenna gain patterns in MATLAB, from public ITU-R
Recommendations. Each function returns gain in dBi at an angle off the
antenna boresight, vectorized over every input, and fails loudly outside the
Recommendation's range.

| Function | Pattern |
|---|---|
| `antenna_f1245_rev1` | Rec. ITU-R F.1245-3 average pattern for fixed-service point-to-point antennas, 1 to 86 GHz |
| `antenna_ap8_annex3_rev1` | Radio Regulations Appendix 8, Annex 3 earth station reference pattern (2024 edition, Volume 2, pp. 266-267); equations chosen by D/lambda |

## Use

```matlab
addpath("src")
g = antenna_f1245_rev1([0 1 2 5 10 30 48 90], 40, 7350, d_m=1.8);
% g = [40.00 35.13 23.25 13.30 5.78 -6.15 -11.22 -11.22] dBi
```

The angle is off boresight (0 to 180 degrees), not azimuth: subtract the
pointing azimuth first and fold the result into 0 to 180. `help
antenna_f1245_rev1` lists the equations, the error identifiers, and the
known limits (the Recommendation's own step at phi_m when D/lambda <= 100;
the Annex 1 side-lobe model and the Note 7 circular-polarization adjustment
aren't implemented).

## Tests

```matlab
runtests("tests")
```

Target MATLAB R2025b, base MATLAB only.
