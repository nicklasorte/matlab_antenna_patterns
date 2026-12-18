classdef test_antenna_ap8_annex3_rev1 < matlab.unittest.TestCase
    % Checks for antenna_ap8_annex3_rev1: hand values, continuity at each
    % breakpoint (the Annex's equations must meet), branch selection by
    % D/lambda, vector input, and errors.
    methods (TestClassSetup)
        function add_src(tc)
            root = fileparts(fileparts(mfilename("fullpath")));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, "src")));
        end
    end

    methods (Static)
        function dl = dlam(d_m, f_mhz)
            dl = d_m*f_mhz/299.792458;
        end
    end

    methods (Test)
        function boresight_is_gmax(tc)
            tc.verifyEqual(antenna_ap8_annex3_rev1(0, 50, 12000, d_m=3), 50, AbsTol=1e-12);
            tc.verifyEqual(antenna_ap8_annex3_rev1(0, 40, 7000), 40, AbsTol=1e-12);
        end

        function large_hand_values(tc)
            % D/lambda = 3*12000/299.792458 = 120.08 (>= 100)
            dl = tc.dlam(3, 12000);
            g = @(p) antenna_ap8_annex3_rev1(p, 50, 12000, d_m=3);
            tc.verifyEqual(g(20), 32 - 25*log10(20), AbsTol=1e-12);     % -0.526 dBi
            tc.verifyEqual(g(20), -0.5257, AbsTol=1e-4);
            tc.verifyEqual(g(90), -10, AbsTol=1e-12);
            tc.verifyEqual(g(180), -10, AbsTol=1e-12);
            pm = 20/dl*sqrt(50 - (2 + 15*log10(dl)));
            pr = 15.85*dl^-0.6;
            tc.verifyEqual(g((pm + pr)/2), 2 + 15*log10(dl), "G1 plateau", AbsTol=1e-12);
        end

        function small_hand_values(tc)
            % D/lambda = 1.2*7000/299.792458 = 28.02 (< 100)
            dl = tc.dlam(1.2, 7000);
            g = @(p) antenna_ap8_annex3_rev1(p, 36, 7000, d_m=1.2);
            tc.verifyEqual(g(10), 52 - 10*log10(dl) - 25*log10(10), AbsTol=1e-12);
            tc.verifyEqual(g(10), 12.5254, AbsTol=1e-4);   % 52 - 14.4748 - 25
            tc.verifyEqual(g(120), 10 - 10*log10(dl), AbsTol=1e-12);  % -4.475 dBi
        end

        function continuous_large(tc)
            dl = tc.dlam(3, 12000);
            g = @(p) antenna_ap8_annex3_rev1(p, 50, 12000, d_m=3);
            pm = 20/dl*sqrt(50 - (2 + 15*log10(dl)));
            pr = 15.85*dl^-0.6;
            tc.verifyEqual(g(pm - 1e-9), g(pm + 1e-9), AbsTol=1e-6);   % main beam meets G1
            % G1 meets 32 - 25 log at phi_r. The Annex's 15.85 rounds 10^1.2
            % (15.849), which leaves a 0.0007 dB step there.
            tc.verifyEqual(g(pr - 1e-9), g(pr + 1e-9), AbsTol=1e-3);
            tc.verifyEqual(g(48 - 1e-9) - g(48 + 1e-9), -0.03, AbsTol=0.005);   % the Annex's 0.03 dB step
        end

        function continuous_small(tc)
            dl = tc.dlam(1.2, 7000);
            g = @(p) antenna_ap8_annex3_rev1(p, 36, 7000, d_m=1.2);
            pm = 20/dl*sqrt(36 - (2 + 15*log10(dl)));
            ps = 100/dl;
            tc.verifyLessThan(pm, ps, "this case has a G1 plateau");
            tc.verifyEqual(g(pm - 1e-9), g(pm + 1e-9), AbsTol=1e-6);
            tc.verifyEqual(g(ps - 1e-9), g(ps + 1e-9), AbsTol=1e-6);
            tc.verifyEqual(g(48 - 1e-9) - g(48 + 1e-9), -0.03, AbsTol=0.005);
        end

        function branch_by_d_over_lambda_not_gain(tc)
            % 49 dBi with D/lambda 80 (< 100): the small-antenna equations, even
            % though the gain is above 48 dBi.
            d = 80*299.792458/10000;
            g = antenna_ap8_annex3_rev1(30, 49, 10000, d_m=d);
            tc.verifyEqual(g, 52 - 10*log10(80) - 25*log10(30), AbsTol=1e-9);
            % 46 dBi with D/lambda 150 (>= 100): the large-antenna equations
            d = 150*299.792458/10000;
            g = antenna_ap8_annex3_rev1(30, 46, 10000, d_m=d);
            tc.verifyEqual(g, 32 - 25*log10(30), AbsTol=1e-9);
        end

        function d_over_lambda_from_gain(tc)
            % No diameter: 20 log10(D/lambda) = gmax - 7.7 (footnote 4)
            dl = 10^((40 - 7.7)/20);
            tc.verifyEqual(antenna_ap8_annex3_rev1(30, 40, 7000), 52 - 10*log10(dl) - 25*log10(30), AbsTol=1e-9);
            tc.verifyEqual(antenna_ap8_annex3_rev1(30, 40, 7000), antenna_ap8_annex3_rev1(30, 40, 7000, d_m=dl*299.792458/7000), AbsTol=1e-9);
        end

        function monotone_main_beam(tc)
            g = antenna_ap8_annex3_rev1(0:0.01:2, 50, 12000, d_m=3);
            tc.verifyTrue(all(diff(g) <= 1e-12));
        end

        function vector_shape_and_loop(tc)
            phi = [0 0.3 1 5 30 48 100 180].';
            gm = [44 50 55];
            v = antenna_ap8_annex3_rev1(phi, gm, 12000);
            tc.verifySize(v, [numel(phi) numel(gm)]);
            for k = 1:numel(phi)
                for j = 1:numel(gm)
                    tc.verifyEqual(v(k, j), antenna_ap8_annex3_rev1(phi(k), gm(j), 12000), AbsTol=1e-12);
                end
            end
        end

        function errors(tc)
            tc.verifyError(@() antenna_ap8_annex3_rev1(181, 50, 12000), 'antenna:ap8:angle');
            tc.verifyError(@() antenna_ap8_annex3_rev1(1, 20, 12000, d_m=3), 'antenna:ap8:gain');
            tc.verifyError(@() antenna_ap8_annex3_rev1(-1, 50, 12000), 'MATLAB:validators:mustBeNonnegative');
            tc.verifyError(@() antenna_ap8_annex3_rev1(1, 50, 0), 'MATLAB:validators:mustBePositive');
        end
    end
end
