classdef testColocCostesRandomization3D < matlab.unittest.TestCase
%TESTCOLOCCOSTESRANDOMIZATION3D  Costes randomisation on volumes, and
% colocPixelBasedRun with [nY nX nZ] input.

    methods (TestClassSetup)
        function addPaths(tc) %#ok<MANU>
            rootDir = fullfile(fileparts(mfilename('fullpath')), '..');
            addpath(fullfile(rootDir, 'src'));
            addpath(fullfile(rootDir, 'utils'));
        end
    end

    methods (Static, Access = private)
        function v = texture(sz, seedVal)
            % smooth random texture, longer along z as an axial PSF
            rng(seedVal);
            v = imgaussfilt3(randn(sz), [1.5 1.5 2]);
            v = v - min(v(:)) + 0.1;
        end
    end

    methods (Test)
        function correlatedVolumesGiveSmallP(tc)
            a = testColocCostesRandomization3D.texture([40 40 16], 1);
            rng(2);
            b = a + 0.02 * randn(size(a));
            [p, r] = colocCostesRandomization3D(a, b, [], 50, [3 4], 5);
            tc.verifyGreaterThan(r, 0.9);
            tc.verifyEqual(p, 0);
        end

        function independentVolumesRarelySignificant(tc)
            % expected 5% at p < 0.05; allow up to 20% over 20 pairs
            nSig = 0;
            for k = 1:20
                a = testColocCostesRandomization3D.texture([32 32 16], 100 + k);
                b = testColocCostesRandomization3D.texture([32 32 16], 200 + k);
                p = colocCostesRandomization3D(a, b, [], 40, [3 4], k);
                nSig = nSig + (p < 0.05);
            end
            tc.verifyLessThanOrEqual(nSig, 4);
        end

        function tooFewBlocksGivesNaN(tc)
            a = rand(20, 20, 8);
            m = false(size(a)); m(2:4, 2:4, 2:4) = true;   % one 3x3x3 block
            [p, r, rNull] = colocCostesRandomization3D(a, a, m, 10, [3 3], 1);
            tc.verifyTrue(isnan(p));
            tc.verifyEqual(r, 1, 'AbsTol', 1e-12);
            tc.verifyTrue(all(isnan(rNull)));
        end

        function blockLargerThanStackErrors(tc)
            a = rand(10, 10, 3);
            tc.verifyError(@() colocCostesRandomization3D(a, a, [], 5, [3 4], 1), ...
                'colocCostesRandomization3D:blockTooLarge');
        end

        function rngSeedReproducible(tc)
            a = testColocCostesRandomization3D.texture([24 24 12], 7);
            b = testColocCostesRandomization3D.texture([24 24 12], 8);
            [~, ~, n1] = colocCostesRandomization3D(a, b, [], 15, [3 3], 42);
            [~, ~, n2] = colocCostesRandomization3D(a, b, [], 15, [3 3], 42);
            tc.verifyEqual(n1, n2);
        end

        function pixelBasedRunOnVolume(tc)
            a = testColocCostesRandomization3D.texture([30 30 12], 11);
            rng(12);
            b = 0.8 * a + 0.005 * randn(size(a));   % texture SD is about 0.07
            p = colocParamsDefault();
            p.nIterations = 20;
            p.blockSizeZ = 3;
            p.rngSeed = 1;
            R = colocPixelBasedRun(a, b, true(size(a)), p);
            tc.verifyGreaterThan(R.pearsonR, 0.9);
            tc.verifyEqual(R.pearsonN, numel(a));
            tc.verifyEqual(size(R.classImage), size(a));
            tc.verifyEqual(numel(R.randNullR), 20);
            tc.verifyLessThan(R.randPValue, 0.05);
        end
    end
end
