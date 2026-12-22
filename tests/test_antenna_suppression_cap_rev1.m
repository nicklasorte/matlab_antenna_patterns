classdef test_antenna_suppression_cap_rev1 < matlab.unittest.TestCase
    % Checks for antenna_suppression_cap_rev1: min(base, gmax - suppression)
    % by angle band; never raises the base; base unchanged outside the table.
    methods (TestClassSetup)
        function add_src(tc)
            root = fileparts(fileparts(mfilename("fullpath")));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, "src")));
        end
    end

    methods (Static)
        function [e, s] = fcc()
            e = [5 10 15 20 30 100 140 180];
            s = [25 29 33 36 42 55 55];
        end
    end

    methods (Test)
        function caps_and_never_raises(tc)
            [e, s] = tc.fcc();
            phi = 0:180;
            base = antenna_f1245_rev1(phi, 40.5, 7125, d_m=1.8);
            g = antenna_suppression_cap_rev1(phi, base, 40.5, e, s);
            tc.verifyLessThanOrEqual(g, base);
            % behind the dish: min(-11.156, 40.5 - 55 = -14.5) = -14.5 dBi
            tc.verifyEqual(g(phi >= 100), repmat(-14.5, 1, nnz(phi >= 100)), AbsTol=1e-12);
            % under 5 degrees: the base, unchanged
            tc.verifyEqual(g(phi < 5), base(phi < 5));
        end

        function band_edges(tc)
            % 100 and 140 degrees fall in the band that starts there; 180 in the last
            e = [5 100 140 180];
            s = [10 20 30];
            g = antenna_suppression_cap_rev1([99.9 100 139.9 140 180], 50, 50, e, s);
            tc.verifyEqual(g, [40 30 30 20 20]);
        end

        function looser_cap_keeps_base(tc)
            % NTIA Cat. A behind a 1.8 m dish: 40.5 - 43 = -2.5, above the base -11.156
            g = antenna_suppression_cap_rev1(180, -11.156, 40.5, [140 180], 43);
            tc.verifyEqual(g, -11.156);
        end

        function expansion(tc)
            g = antenna_suppression_cap_rev1((0:45:180).', [-5 -20], [40 45], [100 180], 50);
            tc.verifySize(g, [5 2]);
            tc.verifyEqual(g(end, :), [-10 -20]);   % min(-5, 40 - 50), min(-20, 45 - 50)
        end

        function errors(tc)
            tc.verifyError(@() antenna_suppression_cap_rev1(181, 0, 40, [5 180], 10), "antenna:supp:angle");
            tc.verifyError(@() antenna_suppression_cap_rev1(10, NaN, 40, [5 180], 10), "antenna:supp:base");
            tc.verifyError(@() antenna_suppression_cap_rev1(10, 0, 40, [5 180], [10 20]), "antenna:supp:table");
            tc.verifyError(@() antenna_suppression_cap_rev1(10, 0, 40, [10 5], 10), "antenna:supp:table");
        end
    end
end
