classdef test_antenna_statgain_rev1 < matlab.unittest.TestCase
    % Checks for antenna_statgain_rev1 against NTIA TM-13-489 Table 4-1.
    % Expected values are worked by hand from the table.
    methods (TestClassSetup)
        function add_src(tc)
            root = fileparts(fileparts(mfilename("fullpath")));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, "src")));
        end
    end
    methods (Test)
        function very_high_gain(tc)
            % 50 dBi: phi_m = 50*sqrt(19.5)/10^2.5 = 0.6982, phi_r = 27.466*10^-1.5 = 0.86855.
            % 0.5: 50 - 4e-4*1e5*0.25 = 40. 0.8: 0.75*50 - 7 = 30.5.
            % 10: 29 - 25 = 4. 48: 29 - 25*log10(48) = -13.0310. Past 48: -13.
            g = antenna_statgain_rev1([0 0.5 0.8 10 48 48.001 180], 50);
            tc.verifyEqual(g, [50 40 30.5 4 -13.0310 -13 -13], AbsTol=1e-4);
        end
        function high_gain(tc)
            % 40 dBi: phi_m = 50*sqrt(17)/100 = 2.0616, phi_r = 2.5.
            % 1: 40 - 4 = 36. 2: 40 - 16 = 24. 2.2: 23. 10: 53 - 20 - 25 = 8.
            % 20: 33 - 25*log10(20) = 0.4743. Past 48: 11 - 20 = -9.
            g = antenna_statgain_rev1([0 1 2 2.2 10 20 60 180], 40);
            tc.verifyEqual(g, [40 36 24 23 8 0.4743 -9 -9], AbsTol=1e-4);
        end
        function medium_gain(tc)
            % 15 dBi: phi_m = 29.153, phi_r = 250/10^0.75 = 44.457, phi_b = 131.8257*10^-0.3 = 66.069.
            % 20: 15 - 4e-4*31.6228*400 = 9.9404. 30: 4.25. 50: 45.5 - 25*log10(50) = 3.0258. 90: 0.
            g = antenna_statgain_rev1([0 20 30 50 90], 15);
            tc.verifyEqual(g, [15 9.9404 4.25 3.0258 0], AbsTol=1e-4);
        end
        function lowest_gain(tc)
            % 10 dBi: phi_r = 79.057, phi_b = 83.176. 81: 48 - 25*log10(81) = 0.2879. 84: 0.
            tc.verifyEqual(antenna_statgain_rev1([79 81 84], 10), [0.5 0.2879 0], AbsTol=1e-4);
        end
        function breakpoints_belong_to_the_inner_range(tc)
            % Table 4-1: each range ends at, and includes, its upper angle.
            % At 40 dBi the plateau (23) includes 2.5; the next branch starts at 33 - 25*log10(2.5) = 23.0515.
            tc.verifyEqual(antenna_statgain_rev1(2.5, 40), 23, AbsTol=1e-12);
            tc.verifyEqual(antenna_statgain_rev1(2.5 + 1e-9, 40), 23.0515, AbsTol=1e-4);
            tc.verifyEqual(antenna_statgain_rev1(48, 40), 33 - 25*log10(48), AbsTol=1e-12);
        end
        function category_edges(tc)
            % 22 and 48 dBi use the higher category.
            % 22: between 47.86 degrees (the lower category's phi_b) and 48 the
            % two differ. At 47.9: 42 - 25*log10(47.9) = -0.0084, against 0.
            tc.verifyEqual(antenna_statgain_rev1(47.9, 22), 42 - 25*log10(47.9), AbsTol=1e-12);
            tc.verifyEqual(antenna_statgain_rev1(47.9, 22 - 1e-9), 0, AbsTol=1e-12);
            % 48: phi_r = 27.466*10^-1.44 = 0.99723; 0.9965 is on the plateau (29).
            % The lower category ends its plateau at 250/10^2.4 = 0.99527: 29 - 25*log10(0.9965) = 29.0381.
            tc.verifyEqual(antenna_statgain_rev1(0.9965, 48), 29, AbsTol=1e-12);
            tc.verifyEqual(antenna_statgain_rev1(0.9965, 48 - 1e-9), 29.0381, AbsTol=1e-4);
        end
        function values_beside_each_breakpoint(tc)
            % Pin the constants in phi_m, phi_r and phi_b.
            % 40 dBi, 2.05 (phi_m = 2.0616): 40 - 4*2.05^2 = 23.19; the plateau is 23.
            tc.verifyEqual(antenna_statgain_rev1(2.05, 40), 23.19, AbsTol=1e-10);
            % 50 dBi (phi_r = 0.868551): 30.5 at 0.8685, and 29 - 25*log10(0.8686) = 30.5295.
            tc.verifyEqual(antenna_statgain_rev1([0.8685 0.8686], 50), [30.5 30.5295], AbsTol=1e-4);
            % 15 dBi, 66.0 (phi_b = 66.069): 45.5 - 25*log10(66) = 0.0114; past phi_b it is 0.
            tc.verifyEqual(antenna_statgain_rev1([66.0 66.1], 15), [0.0114 0], AbsTol=1e-4);
        end
        function continuous_and_falling(tc)
            % The main beam meets the plateau, and the printed constants leave
            % upward steps no larger than 0.06 dB.
            for gmax = [10 14 21.9 22 30 40 47.9 48 55 65]
                g = antenna_statgain_rev1(0:0.001:180, gmax);
                tc.verifyLessThanOrEqual(max(diff(g)), 0.06);
                phi_m = 50*sqrt(0.25*gmax + 7)/10^(gmax/20);
                tc.verifyEqual(antenna_statgain_rev1(phi_m*(1 - 1e-9), gmax), 0.75*gmax - 7, AbsTol=1e-5);
            end
        end
        function matches_loop_over_inputs(tc)
            phi = [0; 0.5; 2; 5; 30; 48; 70; 180];
            gmax = [10 15 22 35 48 60];
            v = antenna_statgain_rev1(phi, gmax);
            tc.verifySize(v, [8 6]);
            for a = 1:8
                for b = 1:6
                    tc.verifyEqual(v(a, b), antenna_statgain_rev1(phi(a), gmax(b)), AbsTol=1e-12);
                end
            end
        end
        function sizes(tc)
            tc.verifySize(antenna_statgain_rev1(zeros(2, 3), 40), [2 3]);
            tc.verifySize(antenna_statgain_rev1(zeros(0, 1), 40), [0 1]);
            tc.verifyError(@() antenna_statgain_rev1(1:3, [40 41]), 'MATLAB:sizeDimensionsMustMatch');
        end
        function errors(tc)
            tc.verifyError(@() antenna_statgain_rev1([1 181], 40), 'antenna:statgain:angle');
            tc.verifyError(@() antenna_statgain_rev1([1 NaN], 40), 'MATLAB:validators:mustBeNonnegative');
            tc.verifyError(@() antenna_statgain_rev1(Inf, 40), 'antenna:statgain:angle');
            tc.verifyError(@() antenna_statgain_rev1(1, [40 9.99]), 'antenna:statgain:gain');
            tc.verifyError(@() antenna_statgain_rev1(-1, 40), 'MATLAB:validators:mustBeNonnegative');
            tc.verifyError(@() antenna_statgain_rev1(1, NaN), 'MATLAB:validators:mustBeFinite');
        end
    end
end
