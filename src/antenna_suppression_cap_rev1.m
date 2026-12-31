function g_dbi = antenna_suppression_cap_rev1(phi_deg, g_base_dbi, gmax_dbi, edges_deg, supp_db)
%ANTENNA_SUPPRESSION_CAP_REV1 Cap a pattern at the main-beam gain minus a suppression table.
%   g_dbi = ANTENNA_SUPPRESSION_CAP_REV1(phi_deg, g_base_dbi, gmax_dbi,
%       edges_deg, supp_db)
%   returns min(g_base_dbi, gmax_dbi - supp_db(band)), where band is the
%   angle band of phi_deg: [edges_deg(k), edges_deg(k+1)), with the last
%   band closed at its right edge. Outside the table (below edges_deg(1),
%   or past its last edge) the base is unchanged. The cap never raises the
%   base. Use it with antenna_suppression_table_rev1 for the regulatory
%   tables (minimum radiation suppression to angle from the main beam), or
%   with edges [from 180] and the front-to-back ratio for a back-lobe cap.
%   Inputs combine by implicit expansion (phi_deg, g_base_dbi, gmax_dbi);
%   edges_deg is a strictly increasing vector, supp_db one value per band.
%   Errors: antenna:supp:angle (phi outside 0 to 180), antenna:supp:base
%   (a non-finite base or gain), antenna:supp:table (edges not increasing,
%   outside 0 to 180, or the wrong number of suppression values).
%   Built-ins: discretize (band of each angle), min.
%   DRAFT//PRE-DECISIONAL.
arguments
    phi_deg double {mustBeReal}
    g_base_dbi double {mustBeReal}
    gmax_dbi double {mustBeReal}
    edges_deg (1, :) double {mustBeReal}
    supp_db (1, :) double {mustBeReal}
end
if any(phi_deg(:) < 0 | phi_deg(:) > 180 | isnan(phi_deg(:)))
    error('antenna:supp:angle', 'phi_deg must be between 0 and 180 degrees.');
end
if any(~isfinite(g_base_dbi(:))) || any(~isfinite(gmax_dbi(:)))
    error('antenna:supp:base', 'g_base_dbi and gmax_dbi must be finite.');
end
if numel(edges_deg) < 2 || any(diff(edges_deg) <= 0) || edges_deg(1) < 0 || edges_deg(end) > 180 || ...
        numel(supp_db) ~= numel(edges_deg) - 1 || any(~isfinite(supp_db))
    error('antenna:supp:table', 'edges_deg must increase within 0 to 180 and supp_db needs one finite value per band.');
end
sz = size(phi_deg + g_base_dbi + gmax_dbi); %#ok<ELARLOG> size after implicit expansion, on purpose
phi_deg = phi_deg + zeros(sz);
g_base_dbi = g_base_dbi + zeros(sz);
gmax_dbi = gmax_dbi + zeros(sz);
band = discretize(phi_deg, edges_deg);       % NaN outside the table
in = ~isnan(band);
cap = inf(sz);                               % no cap outside the table
supp = supp_db(band(in));
cap(in) = gmax_dbi(in) - reshape(supp, size(gmax_dbi(in)));   % shapes agree for row, column, or matrix input
% EQ: gain (dBi) = min(base pattern, Gmax - suppression). The cap only lowers a gain
g_dbi = min(g_base_dbi, cap);
end
