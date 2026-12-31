function [edges_deg, supp_db, category] = antenna_suppression_table_rev1(name, d_m, opts)
%ANTENNA_SUPPRESSION_TABLE_REV1 Regulatory minimum radiation suppression tables, 7 GHz fixed service.
%   [edges_deg, supp_db, category] = ANTENNA_SUPPRESSION_TABLE_REV1(name, d_m)
%   returns the minimum radiation suppression (dB below the main beam) by
%   angle band from the main-beam axis, for antenna_suppression_cap_rev1.
%   Bands are [edges_deg(k), edges_deg(k+1)), the last one closed.
%
%   name "fcc_101_115_cat_a": 47 CFR 101.115(b), antenna standards table,
%     6,875-7,125 MHz, Category A (maximum beamwidth 2.2 degrees, minimum
%     gain 38 dBi; the antenna must meet one of those and the suppression).
%     A commercial fixed-service rule for the band below 7,125 MHz.
%   name "ntia_5_3_5": NTIA Manual (January 2021 edition, rev.), Section
%     5.3.3.3, Table 5.3.5, 7.125-8.5 GHz. Category B (maximum beamwidth
%     4.7 degrees) for parabolic dishes under 1.2 m (4 ft), Category A
%     (2.5 degrees) otherwise (Note 2).
%
%   Name-value option: cat_b_below_m (default 1.2), the NTIA Category B
%   diameter limit (1.22 m treats a nominal 4 ft dish stored as 1.2 m as
%   Category B).
%
%   | Angle (degrees)        | 5-10 | 10-15 | 15-20 | 20-30 | 30-100 | 100-140 | 140-180 |
%   | FCC 6,875-7,125 Cat. A |  25  |  29   |  33   |  36   |   42   |   55    |   55    |
%   | NTIA 7.125-8.5 Cat. A  |  19  |  23   |  28   |  30   |   34   |   35    |   43    |
%   | NTIA 7.125-8.5 Cat. B  |  11  |  17   |  21   |  23   |   27   |   51    |   51    |
%
%   Errors: antenna:supp:name (unknown name), antenna:supp:diameter (d_m
%   not finite and positive; derive it from gain first if it is blank).
%   Built-ins: none needed (a lookup). DRAFT//PRE-DECISIONAL.
arguments
    name (1, 1) string
    d_m (1, 1) double
    opts.cat_b_below_m (1, 1) double {mustBePositive, mustBeFinite} = 1.2
end
if ~(isfinite(d_m) && d_m > 0)
    error('antenna:supp:diameter', 'd_m must be a finite positive diameter in meters.');
end
edges_deg = [5 10 15 20 30 100 140 180];   % Band edges, angle off the main beam (deg)
% BRANCH: name selects the rule. The values are the least suppression (dB below the main beam) in
% each band of angles (deg)
switch name
    case "fcc_101_115_cat_a"
        supp_db = [25 29 33 36 42 55 55];
        category = "A";
    case "ntia_5_3_5"
        if d_m < opts.cat_b_below_m
            supp_db = [11 17 21 23 27 51 51];
            category = "B";
        else
            supp_db = [19 23 28 30 34 35 43];
            category = "A";
        end
    otherwise
        error('antenna:supp:name', 'Unknown suppression table "%s" (fcc_101_115_cat_a or ntia_5_3_5).', name);
end
end
