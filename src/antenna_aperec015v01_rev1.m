function g_dbi = antenna_aperec015v01_rev1(phi_deg, gmax_dbi, opts)
%ANTENNA_APEREC015V01_REV1 Earth station antenna gain, ITU-R BR pattern APEREC015V01.
%   Co-polar gain in dBi at an angle off the antenna boresight, from the
%   ITU Radiocommunication Bureau (BR) antenna pattern library entry
%   APEREC015V01: the Radio Regulations Appendix 30B reference earth
%   station pattern, which uses Rec. ITU-R S.580-6 for D/lambda >= 50. The
%   library extends it for D/lambda < 50 as in Appendix 8, past 20 degrees
%   as in Rec. ITU-R S.465-5, and in the main lobe as in Appendix 7.
%   Fully vectorized: angles, gains, and efficiencies can all be arrays.
%   Library list: https://www.itu.int/en/ITU-R/software/Pages/ant-pattern.aspx
%
%   Syntax
%     g_dbi = antenna_aperec015v01_rev1(phi_deg, gmax_dbi)
%     g_dbi = antenna_aperec015v01_rev1(phi_deg, gmax_dbi, efficiency=0.65)
%
%   Inputs
%     phi_deg     Angle off boresight, degrees, 0 to 180. Not azimuth: find
%                 the angle between the two directions first.
%     gmax_dbi    Main-lobe (boresight) gain, dBi.
%     efficiency  Name-value, optional. Aperture efficiency, above 0 and up
%                 to 1. Default 0.7, the value the BR software uses. It must
%                 be the one that gave gmax_dbi, or D/lambda is wrong.
%
%   Sizes
%     The three inputs combine by implicit expansion, like + and .*. The
%     output has the expanded size.
%
%   Equations (phi in degrees, D/L = D/lambda)
%     D/L   = sqrt(10^(gmax/10)/(efficiency pi^2))
%     G1    = 2 + 15 log10(D/L)          D/L < 50
%             -21 + 25 log10(D/L)        50 <= D/L < 100
%             -1 + 15 log10(D/L)         D/L >= 100
%     phi_m = (20/(D/L)) sqrt(gmax - G1)
%     phi_r = 100/(D/L)                  D/L < 100
%             15.85 (D/L)^-0.6           D/L >= 100
%     phi_b = 10^(42/25), 47.86 degrees
%     All:       gmax - 2.5e-3 (D/L phi)^2            0 <= phi < phi_m
%                G1                                   phi_m <= phi < phi_r
%     D/L >= 50: 29 - 25 log10(phi)                   phi_r <= phi <= 19.95
%                min(-3.5, 32 - 25 log10(phi))        19.95 < phi < phi_b
%                -10                                  phi_b <= phi <= 180
%     D/L < 50:  52 - 10 log10(D/L) - 25 log10(phi)   phi_r <= phi < phi_b
%                10 - 10 log10(D/L)                   phi_b <= phi <= 180
%
%   Example
%     g = antenna_aperec015v01_rev1([0 1 5 10 25 90], 50);
%
%   Errors (identifiers you can catch)
%     antenna:aperec015:angle       Any phi_deg above 180.
%     antenna:aperec015:efficiency  Any efficiency of 0 or less, or above 1.
%     antenna:aperec015:gain        Any gmax_dbi below G1 (phi_m would be
%                                   imaginary). A BR library check.
%     antenna:aperec015:size        phi_r is past phi_b, so D/lambda is below
%                                   about 2.09. A BR library check.
%     MATLAB:validators:*           Negative or complex phi_deg, or
%                                   non-finite gmax_dbi (arguments block).
%   One bad element stops the whole call; nothing comes back as NaN.
%
%   Known limits
%     - An envelope for coordination, not a measured pattern.
%     - The small-dish floor is well above -10 dBi: 10 - 10 log10(D/lambda)
%       is 0 dBi at D/lambda = 10.
%     - Co-polar only, and the same in every plane.
%
%   Built-ins considered: phased.CustomAntennaElement and the Antenna Toolbox
%   reflectors don't have this envelope. Logical indexing handles the branches.

arguments
    phi_deg double {mustBeReal, mustBeNonnegative}
    gmax_dbi double {mustBeReal, mustBeFinite}
    opts.efficiency double {mustBeReal, mustBeFinite} = 0.7
end

eta = opts.efficiency;
if any(eta(:) <= 0 | eta(:) > 1)
    error("antenna:aperec015:efficiency", "efficiency must be above 0 and no more than 1.");
end
sz = size(phi_deg + gmax_dbi + eta); %#ok<ELARLOG> size after implicit expansion, on purpose
phi_deg  = phi_deg  + zeros(sz);
gmax_dbi = gmax_dbi + zeros(sz);
eta      = eta      + zeros(sz);
if any(phi_deg(:) > 180)
    error("antenna:aperec015:angle", "phi_deg must be between 0 and 180 degrees.");
end

dl = sqrt(10.^(gmax_dbi/10)./(eta*pi^2));     % D/lambda
small = dl < 50;
large = dl >= 100;
mid = ~small & ~large;
g1 = 2 + 15*log10(dl);
g1(mid) = -21 + 25*log10(dl(mid));
g1(large) = -1 + 15*log10(dl(large));
bad = gmax_dbi < g1;
if any(bad(:))
    k = find(bad, 1);
    error("antenna:aperec015:gain", "gmax_dbi (%g) is below G1 (%g dBi) for D/lambda = %g (%d element(s)).", ...
        gmax_dbi(k), g1(k), dl(k), nnz(bad));
end
phi_b = 10^(42/25);
phi_r = 100*(1./dl);
phi_r(large) = 15.85*dl(large).^-0.6;
bad = phi_b < phi_r;
if any(bad(:))
    k = find(bad, 1);
    error("antenna:aperec015:size", "D/lambda = %g is too small: phi_r (%g degrees) is past phi_b (%g degrees) (%d element(s)).", ...
        dl(k), phi_r(k), phi_b, nnz(bad));
end
phi_m = 20*(1./dl).*sqrt(gmax_dbi - g1);

in_main = phi_deg < phi_m;
plateau = ~in_main & phi_deg < phi_r;
side = ~in_main & phi_deg >= phi_r & phi_deg < phi_b;
back = ~in_main & phi_deg >= phi_b;
near = side & ~small & phi_deg <= 19.95;
far = side & ~small & phi_deg > 19.95;
g_dbi = NaN(sz);
g_dbi(in_main) = gmax_dbi(in_main) - 2.5e-3*(dl(in_main).*phi_deg(in_main)).^2;
g_dbi(plateau) = g1(plateau);
g_dbi(near) = 29 - 25*log10(phi_deg(near));
g_dbi(far) = min(-3.5, 32 - 25*log10(phi_deg(far)));
g_dbi(back & ~small) = -10;
g_dbi(side & small) = 52 - 10*log10(dl(side & small)) - 25*log10(phi_deg(side & small));
g_dbi(back & small) = 10 - 10*log10(dl(back & small));
end
