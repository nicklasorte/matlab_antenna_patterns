function g_dbi = antenna_statgain_rev1(phi_deg, gmax_dbi)
%ANTENNA_STATGAIN_REV1 Statgain antenna gain, NTIA TM-13-489 Table 4-1.
%   Use this to get the gain in dBi at an angle off the antenna boresight
%   when only the main-beam gain is known. TM-13-489 calls Statgain the
%   default high-gain pattern in Spectrum XXI and iQ-link.
%
%   Syntax
%     g_dbi = antenna_statgain_rev1(phi_deg, gmax_dbi)
%
%   Inputs
%     phi_deg   Angle off boresight, degrees, 0 to 180. Not azimuth: subtract
%               the antenna pointing azimuth first and fold the result into 0 to 180.
%     gmax_dbi  Main-beam (boresight) gain, dBi, 10 or more.
%
%   Sizes (vectorized)
%     The inputs combine by implicit expansion, like + and .*. phi_deg N-by-1
%     with gmax_dbi 1-by-L gives N-by-L, one pattern in each column.
%     Incompatible sizes raise a MATLAB:sizeDimensionsMustMatch error.
%
%   Output
%     g_dbi     Gain in dBi, in the expanded size.
%
%   Equations (phi in degrees, G = gmax_dbi). Each range includes its upper angle.
%     0 to phi_m         G - 4e-4*10^(G/10)*phi^2
%     phi_m to phi_r     0.75*G - 7
%     phi_r to phi_b     G >= 48: 29 - 25*log10(phi)
%                        G < 48:  53 - G/2 - 25*log10(phi)
%     phi_b to 180       G >= 48: -13.  22 <= G < 48: 11 - G/2.  10 <= G < 22: 0
%     phi_m = 50*sqrt(0.25*G + 7)/10^(G/20)
%     phi_r = 27.466*10^(-0.3*G/10) for G >= 48, else 250/10^(G/20)
%     phi_b = 48 for G >= 22, else 131.8257*10^(-G/50)
%
%   Example (values worked by hand from the table)
%     g = antenna_statgain_rev1([0 1 2.2 10 60], 40);
%     % g = [40 36 23 8 -9] dBi
%
%   Errors (identifiers you can catch)
%     antenna:statgain:angle   Any phi_deg above 180.
%     antenna:statgain:gain    Any gmax_dbi below 10 dBi.
%     MATLAB:validators:*      Negative, NaN or complex phi_deg, or non-finite gmax_dbi
%                              (arguments block).
%   One bad element stops the whole call.
%
%   Known limits (read before relying on the result)
%     - TM-13-489 gives these formulas for fixed service antennas. Its Table
%       5-43 gives the same equations as the Rec. ITU-R M.1652-1 pattern for
%       5 GHz radars. That doesn't cover other bands or shaped beams, such as
%       cosecant-squared.
%     - Side lobes are about 3 dB below the Rec. ITU-R F.699-7 peak envelope
%       (TM-13-489 Table 6-6), so changing from F.699 to Statgain lowers the
%       calculated interference. Use a measured pattern when there is one.
%     - Rotationally symmetric: the gain depends only on the off-axis angle.
%     - No frequency or polarization input.
%     - Below 10 dBi, TM-13-489 uses the Wolfgain formula, which isn't here.
%     - Tables 6-14 and 6-15 of TM-13-489 (40 and 41 dBi) print breakpoints of
%       14 and 20 degrees, which don't follow from Table 4-1. This function
%       follows Table 4-1.
%     - The printed constants leave small steps, at most 0.06 dB, at phi_r and phi_b.
%
%   Source: C.W. Wang and T. Keech, "Antenna Models for Electromagnetic
%   Compatibility Analyses," NTIA TM-13-489, October 2012, Section 4.4.2,
%   Table 4-1, pages 4-3 and 4-4.
%   https://www.its.ntia.gov/publications/download/13-489.pdf
%
%   Built-ins considered: interp1 and griddedInterpolant do not fit (the
%   pattern is closed form); logical indexing handles the branches.
arguments
    phi_deg double {mustBeReal, mustBeNonnegative}
    gmax_dbi double {mustBeReal, mustBeFinite}
end
sz = size(phi_deg + gmax_dbi); %#ok<ELARLOG> size after implicit expansion, on purpose
phi = phi_deg + zeros(sz);
g   = gmax_dbi + zeros(sz);
if any(phi(:) > 180)
    error('antenna:statgain:angle', 'phi_deg must be between 0 and 180 degrees.');
end
if any(g(:) < 10)
    error('antenna:statgain:gain', 'Statgain needs gmax_dbi of 10 dBi or more; got %g dBi.', min(g(:)));
end
top = g >= 48;
mid = g >= 22 & ~top;
low = g < 22;
phi_m = 50*sqrt(0.25*g + 7)./10.^(g/20);
phi_r = 250./10.^(g/20);
phi_r(top) = 27.466*10.^(-0.3*g(top)/10);
phi_b = 48*ones(sz);
phi_b(low) = 131.8257*10.^(-g(low)/50);
side = 53 - g/2;                              % level of the 25*log10 branch at 1 degree
side(top) = 29;
g_dbi = zeros(sz);                            % 10 <= G < 22 past phi_b
g_dbi(mid) = 11 - g(mid)/2;
g_dbi(top) = -13;
idx = phi <= phi_b;
g_dbi(idx) = side(idx) - 25*log10(phi(idx));
idx = phi <= phi_r;
g_dbi(idx) = 0.75*g(idx) - 7;
idx = phi <= phi_m;
g_dbi(idx) = g(idx) - 4e-4*10.^(g(idx)/10).*phi(idx).^2;
end
