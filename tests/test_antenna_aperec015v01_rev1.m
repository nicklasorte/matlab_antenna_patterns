classdef test_antenna_aperec015v01_rev1 < matlab.unittest.TestCase
    % Checks for antenna_aperec015v01_rev1: hand values in each D/lambda
    % range, continuity at the breakpoints, vector input, and errors.
    methods (TestClassSetup)
        function add_src(tc)
            root = fileparts(fileparts(mfilename("fullpath")));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, "src")));
        end
    end

    properties (TestParameter)
        dl = {10, 30, 60, 90, 150, 400}        % two in each D/lambda range
    end

    methods (Static)
        function g = gain(dl)
            % Aperture gain at efficiency 0.7, so D/lambda comes back as dl
            g = 10*log10(0.7*(pi*dl)^2);
        end
    end

    methods (Test)
        function boresight_is_gmax(tc, dl)
            tc.verifyEqual(antenna_aperec015v01_rev1(0, tc.gain(dl)), tc.gain(dl), AbsTol=1e-12);
        end

        function small_hand_values(tc)
            % D/lambda = 10: gmax = 10 log10(0.7*986.96) = 28.39398 dBi
            % G1 = 2 + 15 = 17; phi_m = 2 sqrt(11.39398) = 6.751; phi_r = 10
            % 2 degrees: 28.39398 - 0.0025*400 = 27.39398
            % 20 degrees: 52 - 10 - 32.52575 = 9.47425; 90 degrees: 10 - 10 = 0
            g = antenna_aperec015v01_rev1([2 8 20 90 180], tc.gain(10));
            tc.verifyEqual(g, [27.39398 17 9.47425 0 0], AbsTol=1e-4);
        end

        function mid_hand_values(tc)
            % D/lambda = 60: gmax = 10 log10(0.7*35530.6) = 43.9569 dBi
            % G1 = -21 + 44.4538 = 23.4538; phi_m = 1.5093; phi_r = 1.6667
            % 10 degrees: 29 - 25 = 4; 25 degrees: 32 - 34.9485 = -2.9485, capped at -3.5
            % 40 degrees: 32 - 40.0515 = -8.0515; 60 degrees: -10
            g = antenna_aperec015v01_rev1([1.6 10 25 40 60], tc.gain(60));
            tc.verifyEqual(g, [23.4538 4 -3.5 -8.0515 -10], AbsTol=1e-4);
        end

        function large_hand_values(tc)
            % D/lambda = 400: G1 = -1 + 15*2.60206 = 38.0309
            % phi_r = 15.85*400^-0.6 = 0.4353; phi_m = 0.05 sqrt(60.4351 - 38.0309) = 0.2367
            % 5 degrees: 29 - 17.4743 = 11.5257
            g = antenna_aperec015v01_rev1([0.3 5 100], tc.gain(400));
            tc.verifyEqual(g, [38.0309 11.5257 -10], AbsTol=1e-4);
        end

        function meets_at_the_breakpoints(tc, dl)
            gm = tc.gain(dl);
            if dl < 50
                g1 = 2 + 15*log10(dl);
            elseif dl < 100
                g1 = -21 + 25*log10(dl);
            else
                g1 = -1 + 15*log10(dl);
            end
            pm = 20/dl*sqrt(gm - g1);
            pr = 100/dl;
            if dl >= 100
                pr = 15.85*dl^-0.6;            % 15.85 rounds 10^1.2: a 0.0007 dB step
            end
            for p = [pm, pr, 10^(42/25)]
                g = antenna_aperec015v01_rev1(p*[1 - 1e-9, 1 + 1e-9], gm);
                tc.verifyEqual(g(1), g(2), AbsTol=1e-3);
            end
        end

        function never_rises_with_angle(tc, dl)
            g = antenna_aperec015v01_rev1(0:0.01:180, tc.gain(dl));
            tc.verifyTrue(all(g(2:end) <= g(1:end - 1) + 1e-3));
        end

        function efficiency_sets_d_over_lambda(tc)
            % 30 dBi: D/lambda = sqrt(1000/(0.5 pi^2)) = 14.235, so the floor
            % is 10 - 11.53365 = -1.53365; at the default 0.7 it is 12.031, -0.80301
            tc.verifyEqual(antenna_aperec015v01_rev1(90, 30, efficiency=0.5), -1.53365, AbsTol=1e-4);
            tc.verifyEqual(antenna_aperec015v01_rev1(90, 30), -0.80301, AbsTol=1e-4);
        end

        function vector_input_matches_scalars(tc)
            phi = [0 1 10 25 90].';
            gm = [28 44 60];
            g = antenna_aperec015v01_rev1(phi, gm);
            tc.verifySize(g, [5 3]);
            for i = 1:5
                for j = 1:3
                    tc.verifyEqual(g(i, j), antenna_aperec015v01_rev1(phi(i), gm(j)));
                end
            end
            tc.verifySize(antenna_aperec015v01_rev1(zeros(0, 1), 40), [0 1]);
        end

        function errors(tc)
            f = @antenna_aperec015v01_rev1;
            tc.verifyError(@() f(181, 40), "antenna:aperec015:angle");
            tc.verifyError(@() f(-1, 40), "MATLAB:validators:mustBeNonnegative");
            tc.verifyError(@() f(1, NaN), "MATLAB:validators:mustBeFinite");
            tc.verifyError(@() f(1, 40, efficiency=0), "antenna:aperec015:efficiency");
            tc.verifyError(@() f(1, 40, efficiency=1.1), "antenna:aperec015:efficiency");
            tc.verifyError(@() f(1, 5, efficiency=0.01), "antenna:aperec015:gain");   % D/lambda 5.66, G1 13.3
            tc.verifyError(@() f(1, 14), "antenna:aperec015:size");                    % D/lambda 1.91, phi_r 52.5
        end
    end
end
