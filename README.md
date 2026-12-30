# matlab_antenna_patterns

DRAFT//PRE-DECISIONAL. Antenna gain patterns in MATLAB, from public ITU-R
Recommendations and NTIA documents. Each function returns gain in dBi at an angle off the
antenna boresight, vectorized over every input, and fails loudly outside the
source's range.

| Function | Pattern |
|---|---|
| `antenna_f1245_rev1` | Rec. ITU-R F.1245-3 average pattern for fixed-service point-to-point antennas, 1 to 86 GHz |
| `antenna_ap8_annex3_rev1` | Radio Regulations Appendix 8, Annex 3 earth station reference pattern (2024 edition, Volume 2, pp. 266-267); equations chosen by D/lambda |
| `antenna_f699_rev1` | Rec. ITU-R F.699-9 (02/2026) peak-envelope pattern for fixed-service antennas, 1 to 70 GHz (the pattern F.699-9 names for single-entry studies); same equations as Appendix 8 except at D/lambda = 100 |
| `antenna_aperec015v01_rev1` | ITU BR pattern APEREC015V01, the Radio Regulations Appendix 30B reference earth station pattern: Rec. ITU-R S.580-6 for D/lambda of 50 or more, extended to smaller antennas |
| `antenna_statgain_rev1` | Statgain, NTIA TM-13-489 Table 4-1 (October 2012): gain by off-axis angle from the main-beam gain alone, 10 dBi or more |
| `antenna_suppression_cap_rev1` | Caps any pattern at the main-beam gain minus a suppression-by-angle table (never raises it), for regulatory envelopes or a front-to-back ratio |
| `antenna_suppression_table_rev1` | Minimum radiation suppression tables: 47 CFR 101.115 (6,875-7,125 MHz, Category A) and NTIA Manual Table 5.3.5 (7.125-8.5 GHz, Category A or B by diameter) |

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

A capped pattern, for example the NTIA table on an F.1245-3 base:

```matlab
phi = 0:180;
base = antenna_f1245_rev1(phi, 34.2, 7125, d_m=0.9);
[edges, supp] = antenna_suppression_table_rev1("ntia_5_3_5", 0.9);   % Category B
g = antenna_suppression_cap_rev1(phi, base, 34.2, edges, supp);     % -16.8 dBi past 100 degrees
```

## Tests

```matlab
runtests("tests")
```

Target MATLAB R2025b, base MATLAB only.
