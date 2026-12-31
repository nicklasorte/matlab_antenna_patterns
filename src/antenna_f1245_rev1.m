function g_dbi = antenna_f1245_rev1(phi_deg, gmax_dbi, f_mhz, opts)
%ANTENNA_F1245_REV1 Gain of a fixed-service point-to-point antenna, Rec. ITU-R F.1245-3.
%   Use this to get the gain in dBi at an angle off the antenna boresight.
%   It is the average radiation pattern (not the F.699 peak envelope), for
%   one co-polarization, 1 to 86 GHz. Gain is closed form and fully vectorized:
%   angles, gains, frequencies and diameters can all be arrays.
%
%   Syntax
%     g_dbi = antenna_f1245_rev1(phi_deg, gmax_dbi, f_mhz)
%     g_dbi = antenna_f1245_rev1(phi_deg, gmax_dbi, f_mhz, d_m=1.8)
%
%   Inputs
%     phi_deg   Angle off boresight, degrees, 0 to 180. Not azimuth: subtract
%               the antenna pointing azimuth first and fold the result into 0 to 180.
%     gmax_dbi  Main-beam (boresight) gain, dBi.
%     f_mhz     Frequency, MHz, 1000 to 86000. Values above 70000 use the
%               70 to 86 GHz equations.
%     d_m       Name-value, optional. Antenna diameter in meters.
%
%   Sizes (vectorized)
%     The four inputs combine by implicit expansion, like + and .*. Each is a
%     scalar or an array, and the sizes must be compatible. The output has the
%     expanded size. Examples: phi_deg 1-by-N with scalar gmax_dbi gives
%     1-by-N (one antenna, N angles). phi_deg N-by-1 with gmax_dbi 1-by-L
%     gives N-by-L (one pattern per antenna in each column). Incompatible
%     sizes raise a MATLAB:sizeDimensionsMustMatch error.
%
%   Output
%     g_dbi     Gain in dBi, in the expanded size.
%
%   How D/lambda is set (it picks the equations)
%     Without d_m: D/lambda = 10^((gmax_dbi - 7.7)/20) (Note 2).
%     With d_m:    D/lambda = d_m*f_mhz/299.792458.
%     gmax_dbi and d_m are not cross-checked. If you pass both, gmax_dbi only
%     sets the boresight gain and phi_m; d_m sets D/lambda.
%     D/lambda > 100 uses Rec. section 2.1; D/lambda <= 100 uses section 2.2.
%     This is decided per element, so one call can mix both.
%
%   Equations (phi in degrees, D/L = D/lambda)
%     G1    = 2 + 15*log10(D/L)
%     phi_m = (20/(D/L))*sqrt(gmax - G1)
%     phi_r = 12.02*(D/L)^-0.6
%     Main beam, 0 <= phi < phi_m:  gmax - 2.5e-3*(D/L*phi)^2
%     D/L > 100:  G1 up to max(phi_m, phi_r); then 29 - 25*log10(phi) up to
%                 48 degrees (120 above 70 GHz); then -13 dBi (-23 above 70 GHz).
%     D/L <= 100: 39 - 5*log10(D/L) - 25*log10(phi) from phi_m up to 48
%                 degrees (120 above 70 GHz); then -3 - 5*log10(D/L)
%                 (-13 - 5*log10(D/L) above 70 GHz).
%
%   Example (values checked against an independent calculation)
%     g = antenna_f1245_rev1([0 1 2 5 10 30 48 90], 40, 7350, d_m=1.8);
%     % g = [40.00 35.13 23.25 13.30 5.78 -6.15 -11.22 -11.22] dBi
%
%   Errors (identifiers you can catch)
%     antenna:f1245:angle      Any phi_deg above 180.
%     antenna:f1245:frequency  Any f_mhz outside 1000 to 86000.
%     antenna:f1245:gain       Any gmax_dbi below G1 for its D/lambda. The message
%                              names the first element and the count.
%     MATLAB:validators:*      Negative or complex phi_deg, non-finite gmax_dbi, or
%                              non-positive f_mhz or d_m (arguments block).
%   One bad element stops the whole call; nothing comes back as NaN.
%
%   Known limits (read before relying on the result)
%     - The pattern has a step at phi_m when D/lambda <= 100: the parabola and
%       the log branch differ by 0.5 dB at D/lambda = 100, 1.6 dB at 44 and 3.4
%       dB at 10. This comes from the Recommendation's own equations
%       (confirmed against the PDF, 2026-12-16), not a coding error.
%     - Not implemented: the Annex 1 sinusoidal side-lobe model, and the Note 7
%       circular-polarization adjustment (Geff = G - 1.7 dBi within 3 dB of boresight).
%     - Average side lobes, which Note 1 puts 3 dB below the F.699 peak
%       envelope. Annex 1 says the average model is for multiple or
%       time-varying interference entries. Check that this suits a
%       single-entry analysis before using it for one.
%     - No lower limit on D/lambda is enforced; a very small gmax_dbi returns values.
%     - Rotationally symmetric antennas only (Note 5); one co-polarization (Note 4).
%
%   Built-ins considered: interp1 and griddedInterpolant do not fit (the
%   pattern is closed form); logical indexing handles the branches.
arguments
    phi_deg double {mustBeReal, mustBeNonnegative}
    gmax_dbi double {mustBeReal, mustBeFinite}
    f_mhz double {mustBeReal, mustBeFinite, mustBePositive}
    opts.d_m double {mustBeReal, mustBeFinite, mustBePositive} = []
end
% Implicit expansion, as for + and .*: the four inputs must have compatible sizes.
if isempty(opts.d_m)
    d_m = NaN;                                % no diameter: D/lambda from gmax (Note 2)
else
    d_m = opts.d_m;
end
sz = size(phi_deg + gmax_dbi + f_mhz + d_m); %#ok<ELARLOG> size after implicit expansion, on purpose
phi_deg  = phi_deg  + zeros(sz);
gmax_dbi = gmax_dbi + zeros(sz);
f_mhz    = f_mhz    + zeros(sz);
d_m      = d_m      + zeros(sz);
if any(phi_deg(:) > 180)
    error('antenna:f1245:angle', 'phi_deg must be between 0 and 180 degrees.');
end
if any(f_mhz(:) < 1000 | f_mhz(:) > 86000)
    error('antenna:f1245:frequency', 'F.1245-3 covers 1000 to 86000 MHz; got %g to %g MHz.', min(f_mhz(:)), max(f_mhz(:)));
end
% EQ: with no diameter, 20*log10(D/lambda) = Gmax - 7.7 dB
dl = 10.^((gmax_dbi - 7.7)/20);               % Note 2
has_d = ~isnan(d_m);
dl(has_d) = d_m(has_d).*f_mhz(has_d)/299.792458;   % D/lambda, c = 299.792458 Mm/s
% EQ: gain of the first side lobe (dBi): G1 = 2 + 15*log10(D/lambda)
g1 = 2 + 15*log10(dl);
bad = gmax_dbi < g1;
if any(bad(:))
    k = find(bad, 1);
    error('antenna:f1245:gain', 'gmax_dbi (%g) is below G1 (%g dBi) for D/lambda = %g (%d element(s)).', gmax_dbi(k), g1(k), dl(k), nnz(bad));
end
% EQ: end of the main lobe (deg) = 20 * lambda/D * sqrt(Gmax - G1)
phi_m = 20./dl.*sqrt(gmax_dbi - g1);
phi_r = 12.02*dl.^-0.6;
above70 = f_mhz > 70000;                      % 70 to 86 GHz equations
phi_hi    = 48 + 72*above70;
g_hi_100  = -13 - 10*above70;
g_hi_low  = -3 - 10*above70 - 5*log10(dl);
big = dl > 100;
g_dbi = NaN(sz);
in_main = phi_deg < phi_m;
% EQ: main lobe gain (dBi) = Gmax - 2.5e-3 * (D/lambda * phi)^2, with phi in deg
g_dbi(in_main) = gmax_dbi(in_main) - 2.5e-3*(dl(in_main).*phi_deg(in_main)).^2;
plateau_end = max(phi_m, phi_r);
idx = big & ~in_main & phi_deg < plateau_end;
g_dbi(idx) = g1(idx);
idx = big & phi_deg >= plateau_end & phi_deg < phi_hi;
% EQ: average side lobes for D/lambda > 100 (dBi) = 29 - 25*log10(phi)
g_dbi(idx) = 29 - 25*log10(phi_deg(idx));
idx = big & phi_deg >= phi_hi;
g_dbi(idx) = g_hi_100(idx);
idx = ~big & ~in_main & phi_deg < phi_hi;
% EQ: average side lobes for D/lambda <= 100 (dBi) = 39 - 5*log10(D/lambda) - 25*log10(phi)
g_dbi(idx) = 39 - 5*log10(dl(idx)) - 25*log10(phi_deg(idx));
idx = ~big & phi_deg >= phi_hi;
g_dbi(idx) = g_hi_low(idx);
end
