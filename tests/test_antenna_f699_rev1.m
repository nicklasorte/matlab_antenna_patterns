classdef test_antenna_f699_rev1 < matlab.unittest.TestCase
    % Checks for antenna_f699_rev1, Rec. ITU-R F.699-9 peak envelope, 1 to
    % 70 GHz: hand values worked out below, the D/lambda > 100 branch, D/lambda
    % from gain, agreement with the Appendix 8 function (same equations for
    % D/lambda < 100), vector input, and errors.
    methods (TestClassSetup)
        function add_src(tc)
            root = fileparts(fileparts(mfilename("fullpath")));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, "src")));
        end
    end

    methods (Test)
        function boresight_is_gmax(tc)
            tc.verifyEqual(antenna_f699_rev1(0, 40.5, 7125, d_m=1.8), 40.5, AbsTol=1e-12);
        end

        function small_dish_hand_values(tc)
            % 1.8 m at 7125 MHz: D/lambda = 1.8*7125/299.792458 = 42.7796
            % back lobe 10 - 10 log10(42.7796) = 10 - 16.3124 = -6.3124 dBi
            % at 10 degrees: 52 - 16.3124 - 25 log10(10) = 10.6876 dBi
            g = @(p) antenna_f699_rev1(p, 40.5, 7125, d_m=1.8);
            tc.verifyEqual(g([48 90 180]), repmat(-6.3124, 1, 3), AbsTol=1e-4);
            tc.verifyEqual(g(10), 10.6876, AbsTol=1e-4);
            % 0.9 m, 34.2 dBi: D/lambda = 21.3898; back 10 - 13.3021 = -3.3021 dBi
            tc.verifyEqual(antenna_f699_rev1(180, 34.2, 7125, d_m=0.9), -3.3021, AbsTol=1e-4);
        end

        function large_dish_branch(tc)
            % 4.5 m at 7125 MHz: D/lambda = 106.95 > 100
            % back lobe -10 dBi; at 20 degrees 32 - 25 log10(20) = -0.5257 dBi
            % (phi_r = 15.85*106.95^-0.6 = 0.9606 degrees, so 20 is on the side-lobe line)
            g = @(p) antenna_f699_rev1(p, 47, 7125, d_m=4.5);
            tc.verifyEqual(g(180), -10, AbsTol=1e-12);
            tc.verifyEqual(g(20), -0.5257, AbsTol=1e-4);
        end

        function dlambda_from_gain(tc)
            % No diameter: 20 log10(D/lambda) = 40.5 - 7.7, D/lambda = 43.652
            % back lobe 10 - 10 log10(43.652) = -6.4000 dBi
            tc.verifyEqual(antenna_f699_rev1(180, 40.5, 7125), -6.4000, AbsTol=1e-4);
        end

        function same_as_appendix8_below_100(tc)
            % F.699-9 sections 2.1.1 and 2.2.1 and RR Appendix 8, Annex 3 have the
            % same equations; they differ only at D/lambda = 100 exactly
            phi = (0:0.5:180).';
            d = [0.6 0.9 1.2 1.8 2.4 3.0 3.7];
            g = [31 34.2 37 40.5 43 45 46.5];
            for k = 1:numel(d)
                tc.verifyEqual(antenna_f699_rev1(phi, g(k), 7125, d_m=d(k)), ...
                    antenna_ap8_annex3_rev1(phi, g(k), 7125, d_m=d(k)), AbsTol=1e-12);
            end
        end

        function vectorized(tc)
            g = antenna_f699_rev1((0:10:180).', [38 41 44], 7125);
            tc.verifySize(g, [19 3]);
            tc.verifyEqual(g(:, 2), antenna_f699_rev1((0:10:180).', 41, 7125), AbsTol=1e-12);
        end

        function errors(tc)
            tc.verifyError(@() antenna_f699_rev1(181, 40, 7125), "antenna:f699:angle");
            tc.verifyError(@() antenna_f699_rev1(10, 40, 500), "antenna:f699:frequency");
            tc.verifyError(@() antenna_f699_rev1(10, 40, 80000), "antenna:f699:frequency");
            tc.verifyError(@() antenna_f699_rev1(10, 10, 7125, d_m=1.8), "antenna:f699:gain");
        end
    end
end
