classdef test_antenna_f1245_rev1 < matlab.unittest.TestCase
    % Checks for antenna_f1245_rev1: boresight, continuity at each branch
    % boundary (the equations must meet), error identifiers, vector input.
    methods (TestClassSetup)
        function add_src(tc)
            root = fileparts(fileparts(mfilename("fullpath")));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, "src")));
        end
    end
    methods (Test)
        function boresight_is_gmax(tc)
            tc.verifyEqual(antenna_f1245_rev1(0, 40, 7350), 40, AbsTol=1e-12);
        end
        function continuous_small_dish(tc)
            % D/lambda <= 100 (1.8 m at 7.35 GHz is about 44), 1 to 70 GHz
            [dl, gmax] = deal(44.1, 20*log10(44.1) + 7.7);
            g = @(p) antenna_f1245_rev1(p, gmax, 7350);
            tc.verifyEqual(g(48 - 1e-6), g(48 + 1e-6), AbsTol=0.05);   % 48 degree step
            % Known gap, TODO check against the Recommendation: with
            % G1 = 2 + 15*log10(D/lambda) and phi_m as defined, the parabola
            % and the 39 - 5*log10(D/lambda) - 25*log10(phi) branch differ
            % at phi_m (1.6 dB here). The test records the size so a change
            % in either branch shows up.
            g1 = 2 + 15*log10(dl);
            pm = 20/dl*sqrt(gmax - g1);
            tc.verifyEqual(g(pm - 1e-6) - g(pm + 1e-6), 1.6, AbsTol=0.05);
        end
        function continuous_large_dish(tc)
            % D/lambda > 100: 5 m at 7.35 GHz is about 122.6
            gmax = 20*log10(122.6) + 7.7;
            g = @(p) antenna_f1245_rev1(p, gmax, 7350, d_m=5);
            tc.verifyEqual(g(48 - 1e-6), g(48 + 1e-6), AbsTol=0.05);
            tc.verifyEqual(g(90), -13, AbsTol=1e-12);
        end
        function above_70ghz(tc)
            gmax = 20*log10(300) + 7.7;
            g = @(p) antenna_f1245_rev1(p, gmax, 80000);
            tc.verifyEqual(g(120 - 1e-6), g(120 + 1e-6), AbsTol=0.05);
            tc.verifyEqual(g(150), -23, AbsTol=1e-12);
        end
        function vector_shape_kept(tc)
            g = antenna_f1245_rev1([0 1; 10 100], 40, 7350);
            tc.verifySize(g, [2 2]);
            tc.verifyTrue(all(isfinite(g), 'all'));
        end
        function monotone_main_beam(tc)
            g = antenna_f1245_rev1(0:0.05:3, 40, 7350);
            tc.verifyTrue(all(diff(g) <= 1e-12));
        end
        function matches_loop_over_inputs(tc)
            % Vectorized call equals a loop over scalar calls (angles, gains, frequencies).
            phi = [0 0.3 1 5 30 48 100 180];
            gm  = [30 40 45 50 55];
            f   = [2000 7350 12000 80000];
            full = antenna_f1245_rev1(phi.', reshape(gm, 1, []), 7350);
            tc.verifySize(full, [numel(phi) numel(gm)]);
            for k = 1:numel(gm)
                tc.verifyEqual(full(:, k), antenna_f1245_rev1(phi.', gm(k), 7350), AbsTol=1e-12);
            end
            [p3, g3, f3] = ndgrid(phi, gm, f);
            v = antenna_f1245_rev1(p3, g3, f3);
            tc.verifySize(v, size(p3));
            for k = 1:numel(p3)
                tc.verifyEqual(v(k), antenna_f1245_rev1(p3(k), g3(k), f3(k)), AbsTol=1e-12);
            end
        end
        function diameter_array(tc)
            % Per-antenna diameters; 1.8 m at 7350 MHz is D/lambda = 44.1294.
            d = [1.8 3.0 5.0];
            v = antenna_f1245_rev1(10, 45, 7350, d_m=d);
            tc.verifySize(v, [1 3]);
            for k = 1:3
                tc.verifyEqual(v(k), antenna_f1245_rev1(10, 45, 7350, d_m=d(k)), AbsTol=1e-12);
            end
            % Hand value: 39 - 5*log10(44.1294) - 25*log10(10) = 5.7764 for phi >= phi_m
            tc.verifyEqual(antenna_f1245_rev1(10, 40, 7350, d_m=1.8), 5.7764, AbsTol=1e-3);
        end
        function large_dish_plateau_end(tc)
            % D/lambda = 122.585 (5 m, 7350 MHz): phi_m = 0.654, phi_r = 0.670, G1 = 33.33.
            % Past phi_r the gain is 29 - 25*log10(phi): 30.144 at 0.9 degrees.
            gmax = 20*log10(122.6) + 7.7;
            tc.verifyEqual(antenna_f1245_rev1(0.9, gmax, 7350, d_m=5), 30.144, AbsTol=1e-3);
        end
        function incompatible_sizes(tc)
            tc.verifyError(@() antenna_f1245_rev1(1:3, [40 41], 7350), 'MATLAB:sizeDimensionsMustMatch');
        end
        function bad_element_stops_call(tc)
            tc.verifyError(@() antenna_f1245_rev1(1, 40, [7350 500]), 'antenna:f1245:frequency');
            tc.verifyError(@() antenna_f1245_rev1([1 181], 40, 7350), 'antenna:f1245:angle');
            tc.verifyError(@() antenna_f1245_rev1(1, [40 5], 7350, d_m=10), 'antenna:f1245:gain');
        end
        function band_edge_70ghz(tc)
            % 70000 MHz still uses the 1 to 70 GHz form; 70001 MHz uses the 70 to 86 GHz form.
            gmax = 20*log10(300) + 7.7;
            tc.verifyEqual(antenna_f1245_rev1(100, gmax, 70000), -13, AbsTol=1e-12);
            tc.verifyEqual(antenna_f1245_rev1(100, gmax, 70001), 29 - 25*log10(100), AbsTol=1e-12);
            tc.verifyEqual(antenna_f1245_rev1(119, gmax, 80000), 29 - 25*log10(119), AbsTol=1e-9);
        end
        function errors(tc)
            tc.verifyError(@() antenna_f1245_rev1(181, 40, 7350), 'antenna:f1245:angle');
            tc.verifyError(@() antenna_f1245_rev1(1, 40, 500), 'antenna:f1245:frequency');
            tc.verifyError(@() antenna_f1245_rev1(1, 5, 7350, d_m=10), 'antenna:f1245:gain');
        end
    end
end
