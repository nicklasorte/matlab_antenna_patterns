function g_dbi = antenna_ap8_annex3_rev1(phi_deg, gmax_dbi, f_mhz, opts)
%ANTENNA_AP8_ANNEX3_REV1 Earth station antenna gain, ITU Radio Regulations Appendix 8, Annex 3.
%   Gain in dBi at an angle off the antenna boresight, from the reference
%   pattern in Radio Regulations Appendix 8, Annex 3 ("Radiation patterns
%   for earth station antennas to be used when they are not published"),
%   Edition of 2024, Volume 2, pages 266 to 267 (the same in the 2016 and
%   2020 editions). Fully vectorized: angles, gains, frequencies and
%   diameters can all be arrays.
%
%   Syntax
%     g_dbi = antenna_ap8_annex3_rev1(phi_deg, gmax_dbi, f_mhz)
%     g_dbi = antenna_ap8_annex3_rev1(phi_deg, gmax_dbi, f_mhz, d_m=2.4)
%
%   Inputs
%     phi_deg   Angle off boresight, degrees, 0 to 180. Not azimuth: subtract
%               the pointing direction first and fold the result into 0 to 180.
%     gmax_dbi  Main-lobe (boresight) gain, dBi.
%     f_mhz     Frequency, MHz (positive). The Annex gives no frequency range.
%     d_m       Name-value, optional. Antenna diameter in meters.
%
%   Sizes
%     The four inputs combine by implicit expansion, like + and .*. The
%     output has the expanded size.
%
%   How D/lambda is set (it picks the equations)
%     With d_m:    D/lambda = d_m*f_mhz/299.792458.
%     Without d_m: 20 log10(D/lambda) = gmax_dbi - 7.7 (Annex footnote 4).
%     D/lambda >= 100 uses the first set of equations, D/lambda < 100 the
%     second. The Annex selects by D/lambda; its "about 48 dBi" is only the
%     approximate equivalent gain, not a separate test. One call can mix both.
%
%   Equations (phi in degrees, D/L = D/lambda)
%     G1    = 2 + 15 log10(D/L)
%     phi_m = (20/(D/L)) sqrt(gmax - G1)
%     phi_r = 15.85 (D/L)^-0.6
%     D/L >= 100:
%       gmax - 2.5e-3 (D/L phi)^2     0 <= phi < phi_m
%       G1                            phi_m <= phi < phi_r
%       32 - 25 log10(phi)            phi_r <= phi < 48
%       -10                           48 <= phi <= 180
%     D/L < 100:
%       gmax - 2.5e-3 (D/L phi)^2     0 <= phi < phi_m
%       G1                            phi_m <= phi < 100/(D/L)
%       52 - 10 log10(D/L) - 25 log10(phi)   100/(D/L) <= phi < 48
%       10 - 10 log10(D/L)            48 <= phi <= 180
%     When phi_m is past the end of the G1 range, the G1 range is empty and
%     the main beam meets the side-lobe equation directly.
%
%   Example
%     g = antenna_ap8_annex3_rev1([0 0.5 1 5 20 48 90], 50, 12000, d_m=3);
%
%   Errors (identifiers you can catch)
%     antenna:ap8:angle    Any phi_deg above 180.
%     antenna:ap8:gain     Any gmax_dbi below G1 for its D/lambda (phi_m
%                          would be imaginary). The message names the first
%                          element and the count.
%     MATLAB:validators:*  Negative or complex phi_deg, non-finite gmax_dbi,
%                          or non-positive f_mhz or d_m (arguments block).
%   One bad element stops the whole call; nothing comes back as NaN.
%
%   Known limits
%     - The Annex is for use when no measured pattern and no accepted ITU-R
%       Recommendation pattern are available, and allows the pattern to be
%       "modified as appropriate to achieve a better representation of the
%       actual antenna pattern".
%     - The pattern steps by up to 0.03 dB at 48 degrees (the side-lobe
%       equation reaches -10.03 dBi there, for D/lambda >= 100).
%     - Rotationally symmetric, one co-polarization.
%
%   Built-ins considered: interp1 and griddedInterpolant do not fit (the
%   pattern is closed form); logical indexing handles the branches.

arguments
    phi_deg double {mustBeReal, mustBeNonnegative}
    gmax_dbi double {mustBeReal, mustBeFinite}
    f_mhz double {mustBeReal, mustBeFinite, mustBePositive}
    opts.d_m double {mustBeReal, mustBeFinite, mustBePositive} = []
end

if isempty(opts.d_m)
    d_m = NaN;                                % no diameter: D/lambda from gmax (footnote 4)
else
    d_m = opts.d_m;
end
sz = size(phi_deg + gmax_dbi + f_mhz + d_m); %#ok<ELARLOG> size after implicit expansion, on purpose
phi_deg  = phi_deg  + zeros(sz);
gmax_dbi = gmax_dbi + zeros(sz);
f_mhz    = f_mhz    + zeros(sz);
d_m      = d_m      + zeros(sz);
if any(phi_deg(:) > 180)
    error('antenna:ap8:angle', 'phi_deg must be between 0 and 180 degrees.');
end

% EQ: with no diameter, 20*log10(D/lambda) = Gmax - 7.7 dB
dl = 10.^((gmax_dbi - 7.7)/20);               % footnote 4
has_d = ~isnan(d_m);
dl(has_d) = d_m(has_d).*f_mhz(has_d)/299.792458;   % D/lambda, c = 299.792458 Mm/s
% EQ: gain of the first side lobe (dBi): G1 = 2 + 15*log10(D/lambda)
g1 = 2 + 15*log10(dl);
bad = gmax_dbi < g1;
if any(bad(:))
    k = find(bad, 1);
    error('antenna:ap8:gain', 'gmax_dbi (%g) is below G1 (%g dBi) for D/lambda = %g (%d element(s)).', ...
        gmax_dbi(k), g1(k), dl(k), nnz(bad));
end
% EQ: end of the main lobe (deg) = 20 * lambda/D * sqrt(Gmax - G1)
phi_m = 20./dl.*sqrt(gmax_dbi - g1);
big = dl >= 100;
phi_side = 100./dl;                           % D/L < 100: side lobes start at 100 lambda/D
phi_side(big) = 15.85*dl(big).^-0.6;          % D/L >= 100: side lobes start at phi_r

g_dbi = NaN(sz);
in_main = phi_deg < phi_m;
% EQ: main lobe gain (dBi) = Gmax - 2.5e-3 * (D/lambda * phi)^2, with phi in deg
g_dbi(in_main) = gmax_dbi(in_main) - 2.5e-3*(dl(in_main).*phi_deg(in_main)).^2;
idx = ~in_main & phi_deg < phi_side;
g_dbi(idx) = g1(idx);
side = ~in_main & phi_deg >= phi_side & phi_deg < 48;
idx = side & big;
% EQ: side lobes for a large dish (dBi) = 32 - 25*log10(phi)
g_dbi(idx) = 32 - 25*log10(phi_deg(idx));
idx = side & ~big;
% EQ: side lobes for a small dish (dBi) = 52 - 10*log10(D/lambda) - 25*log10(phi)
g_dbi(idx) = 52 - 10*log10(dl(idx)) - 25*log10(phi_deg(idx));
idx = ~in_main & phi_deg >= 48 & big;
g_dbi(idx) = -10;
idx = ~in_main & phi_deg >= 48 & ~big;
g_dbi(idx) = 10 - 10*log10(dl(idx));
end
