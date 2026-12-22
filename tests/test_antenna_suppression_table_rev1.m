classdef test_antenna_suppression_table_rev1 < matlab.unittest.TestCase
    % Checks for antenna_suppression_table_rev1: the FCC 47 CFR 101.115
    % (6,875-7,125 MHz, Category A) and NTIA Manual Table 5.3.5 (7.125-8.5 GHz)
    % rows exactly, and the NTIA category by diameter.
    methods (TestClassSetup)
        function add_src(tc)
            root = fileparts(fileparts(mfilename("fullpath")));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, "src")));
        end
    end

    methods (Test)
        function fcc_row(tc)
            [e, s, cat] = antenna_suppression_table_rev1("fcc_101_115_cat_a", 1.8);
            tc.verifyEqual(e, [5 10 15 20 30 100 140 180]);
            tc.verifyEqual(s, [25 29 33 36 42 55 55]);
            tc.verifyEqual(cat, "A");
        end

        function ntia_rows(tc)
            [e, s, cat] = antenna_suppression_table_rev1("ntia_5_3_5", 1.8);
            tc.verifyEqual(e, [5 10 15 20 30 100 140 180]);
            tc.verifyEqual(s, [19 23 28 30 34 35 43]);
            tc.verifyEqual(cat, "A");
            [~, s, cat] = antenna_suppression_table_rev1("ntia_5_3_5", 0.9);
            tc.verifyEqual(s, [11 17 21 23 27 51 51]);
            tc.verifyEqual(cat, "B");
        end

        function category_boundary(tc)
            [~, ~, c1] = antenna_suppression_table_rev1("ntia_5_3_5", 1.19);
            [~, ~, c2] = antenna_suppression_table_rev1("ntia_5_3_5", 1.2);
            [~, ~, c3] = antenna_suppression_table_rev1("ntia_5_3_5", 1.2, cat_b_below_m=1.22);
            tc.verifyEqual([c1 c2 c3], ["B" "A" "B"]);
        end

        function errors(tc)
            tc.verifyError(@() antenna_suppression_table_rev1("ntia_5_3_5", NaN), "antenna:supp:diameter");
            tc.verifyError(@() antenna_suppression_table_rev1("other", 1.8), "antenna:supp:name");
        end
    end
end
