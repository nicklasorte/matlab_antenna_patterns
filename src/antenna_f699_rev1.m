function g_dbi = antenna_f699_rev1(phi_deg, gmax_dbi, f_mhz, opts)
%ANTENNA_F699_REV1 Peak-envelope gain of a fixed-service antenna, Rec. ITU-R F.699-9, 1 to 70 GHz.
%   Gain in dBi at an angle off the antenna boresight, from the reference
%   pattern in Recommendation ITU-R F.699-9 (02/2026), sections 2.1.1
%   (D/lambda > 100) and 2.2.1 (D/lambda <= 100), for 1 to 70 GHz. It is
%   the side-lobe peak envelope, the pattern F.699-9 names for single-entry
%   studies (F.1245 gives average side lobes). Fully vectorized like
%   antenna_f1245_rev1.
%   Syntax
%     g_dbi = antenna_f699_rev1(phi_deg, gmax_dbi, f_mhz)
%     g_dbi = antenna_f699_rev1(phi_deg, gmax_dbi, f_mhz, d_m=1.8)
%   Inputs
%     phi_deg   Angle off boresight, degrees, 0 to 180 (fold azimuth first).
%     gmax_dbi  Main-beam gain, dBi.
%     f_mhz     Frequency, MHz, 1000 to 70000.
%     d_m       Name-value, optional. Antenna diameter in meters.
%   How D/lambda is set
%     With d_m:    D/lambda = d_m*f_mhz/299.792458.
%     Without d_m: 20 log10(D/lambda) = gmax_dbi - 7.7 (F.699-9 note).
%   Equations (phi in degrees, D/L = D/lambda)
%     G1    = 2 + 15 log10(D/L)
%     phi_m = (20/(D/L)) sqrt(gmax - G1)
%     phi_r = 15.85 (D/L)^-0.6
%     D/L > 100:
%       gmax - 2.5e-3 (D/L phi)^2          0 <= phi < phi_m
%       G1                                 phi_m <= phi < phi_r
%       32 - 25 log10(phi)                 phi_r <= phi < 48
%       -10                                48 <= phi <= 180
%     D/L <= 100:
%       gmax - 2.5e-3 (D/L phi)^2          0 <= phi < phi_m
%       G1                                 phi_m <= phi < 100/(D/L)
%       52 - 10 log10(D/L) - 25 log10(phi) 100/(D/L) <= phi < 48
%       10 - 10 log10(D/L)                 48 <= phi <= 180
%   These are the equations of Radio Regulations Appendix 8, Annex 3
%   (antenna_ap8_annex3_rev1) except at D/lambda = 100 exactly, where
%   F.699-9 uses the second set and Appendix 8 the first.
%   Errors (identifiers)
%     antenna:f699:angle      phi_deg above 180.
%     antenna:f699:frequency  f_mhz outside 1000 to 70000 (F.699-9 has other
%                             equations below 1 GHz and above 70 GHz; not
%                             implemented).
%     antenna:f699:gain       gmax_dbi below G1 for its D/lambda.
%   Known limits: rotationally symmetric antennas, one co-polarization; the
%   Recommendation's Note 2 says the pattern is not a maximum limit for real
%   antennas.
%   Built-ins considered: interp1 and griddedInterpolant do not fit (the
%   pattern is closed form); logical indexing handles the branches.
%   DRAFT//PRE-DECISIONAL.
arguments
    phi_deg double {mustBeReal, mustBeNonnegative}
    gmax_dbi double {mustBeReal, mustBeFinite}
    f_mhz double {mustBeReal, mustBeFinite, mustBePositive}
    opts.d_m double {mustBeReal, mustBeFinite, mustBePositive} = []
end
if isempty(opts.d_m)
    d_m = NaN;                                % no diameter: D/lambda from gmax
else
    d_m = opts.d_m;
end
sz = size(phi_deg + gmax_dbi + f_mhz + d_m); %#ok<ELARLOG> size after implicit expansion, on purpose
phi_deg  = phi_deg  + zeros(sz);
gmax_dbi = gmax_dbi + zeros(sz);
f_mhz    = f_mhz    + zeros(sz);
d_m      = d_m      + zeros(sz);
if any(phi_deg(:) > 180)
    error('antenna:f699:angle', 'phi_deg must be between 0 and 180 degrees.');
end
if any(f_mhz(:) < 1000 | f_mhz(:) > 70000)
    error('antenna:f699:frequency', 'antenna_f699_rev1 covers 1000 to 70000 MHz (F.699-9 sections 2.1.1 and 2.2.1); got %g to %g MHz.', ...
        min(f_mhz(:)), max(f_mhz(:)));
end
% EQ: with no diameter, 20*log10(D/lambda) = Gmax - 7.7 dB
dl = 10.^((gmax_dbi - 7.7)/20);
has_d = ~isnan(d_m);
dl(has_d) = d_m(has_d).*f_mhz(has_d)/299.792458;
% EQ: gain of the first side lobe (dBi): G1 = 2 + 15*log10(D/lambda)
g1 = 2 + 15*log10(dl);
bad = gmax_dbi < g1;
if any(bad(:))
    k = find(bad, 1);
    error('antenna:f699:gain', 'gmax_dbi (%g) is below G1 (%g dBi) for D/lambda = %g (%d element(s)).', ...
        gmax_dbi(k), g1(k), dl(k), nnz(bad));
end
% EQ: end of the main lobe (deg) = 20 * lambda/D * sqrt(Gmax - G1)
phi_m = 20./dl.*sqrt(gmax_dbi - g1);
big = dl > 100;
phi_side = 100./dl;                           % D/L <= 100: side lobes from 100 lambda/D
phi_side(big) = 15.85*dl(big).^-0.6;          % D/L > 100: side lobes from phi_r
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
