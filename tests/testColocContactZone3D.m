classdef testColocContactZone3D < matlab.unittest.TestCase
%TESTCOLOCCONTACTZONE3D  Unit tests for colocContactZone3D (the 3D
% contact-zone test on label volumes with anisotropic voxels).
%
% USAGE
%   results = runtests('tests/testColocContactZone3D');
%
% COVERAGE
%   Zone = brute-force anisotropic distance rule; distance 0 = overlap   — 2 tests
%   Objects mode: puncta at the junction -> pMore small; per-object rows — 1 test
%   Intensity mode: junction signal -> enriched, pMore small             — 1 test
%   Cells: extruded 2D labels split the objects; no cells = one window   — 2 tests
%   Columns (volumes, section 0, labels); argument errors                — 2 tests
%
% REQUIREMENTS: OrganelleDistances_sandbox/src (shuffleObjectsInWindow),
% added automatically if found next to this repo.

    properties (Constant)
        Sz  = [60 60 10]
        Sp  = [0.1 0.1 0.25]
    end

    methods (TestClassSetup)
        function addPaths(tc) %#ok<MANU>
            root = fullfile(fileparts(mfilename('fullpath')), '..');
            addpath(fullfile(root, 'src'));
            sib = fullfile(root, '..', 'OrganelleDistances_sandbox', 'src');
            if isfolder(sib), addpath(sib); end
        end
    end

    methods (Static, Access = private)
        function [LA, LB, LT, junction] = network()
            % A = 3 slabs along X; B = 2 boxes beside each (gap of 2 rows);
            % test = one voxel in the gap next to each box
            sz = testColocContactZone3D.Sz;
            LA = zeros(sz); LB = zeros(sz); LT = zeros(sz);
            junction = false(sz);
            nb = 0;
            for k = 1:3
                r = 10 + 15 * (k - 1);
                LA(r:r+1, 5:55, 4:6) = k;
                for c0 = [15 40]
                    nb = nb + 1;
                    LB(r+4:r+7, c0:c0+3, 4:6) = nb;
                    LT(r+3, c0+1, 5) = nb;
                    junction(r+2:r+3, c0:c0+3, 4:6) = true;
                end
            end
        end

        function D = bruteDist(M, sp)
            % distance (um) from every voxel to the nearest voxel of M
            [r, c, z] = ind2sub(size(M), find(M));
            [R, C, Zq] = ndgrid(1:size(M, 1), 1:size(M, 2), 1:size(M, 3));
            D = inf(size(M));
            for k = 1:numel(r)
                D = min(D, sqrt(((R - r(k)) * sp(2)).^2 + ((C - c(k)) * sp(1)).^2 + ((Zq - z(k)) * sp(3)).^2));
            end
        end
    end

    methods (Test)
        function zoneMatchesBruteForce(tc)
            sz = [20 20 7]; sp = [0.1 0.1 0.3];
            LA = zeros(sz); LA(5:6, 3:17, 3) = 1;
            LB = zeros(sz); LB(9:11, 8:11, 5:6) = 1;
            P = struct('distanceA', 0.45, 'distanceB', 0.35, 'mode', 'intensity', 'nShuffles', 0);
            [C, ~, Z] = colocContactZone3D(struct('labels', LA), struct('labels', LB), ones(sz), [], sp, P, 'f');
            nearA = testColocContactZone3D.bruteDist(LA > 0, sp) <= 0.45 + 1e-9;
            nearB = testColocContactZone3D.bruteDist(LB > 0, sp) <= 0.35 + 1e-9;
            tc.verifyEqual(Z == 4, nearA & nearB);
            tc.verifyEqual(Z == 2, nearA & ~nearB);
            tc.verifyEqual(Z == 3, nearB & ~nearA);
            tc.verifyEqual(C{1}.zoneVolume, nnz(nearA & nearB) * prod(sp), 'AbsTol', 1e-12);
            tc.verifyEqual(C{1}.cellID, 0);
        end

        function distanceZeroIsOverlap(tc)
            sz = [20 20 6]; sp = [0.1 0.1 0.3];
            LA = zeros(sz); LA(5:10, 5:10, 2:4) = 1;
            LB = zeros(sz); LB(8:14, 8:14, 3:5) = 1;
            P = struct('distanceA', 0, 'distanceB', 0, 'mode', 'intensity', 'nShuffles', 0);
            [~, ~, Z] = colocContactZone3D(struct('labels', LA), struct('labels', LB), ones(sz), [], sp, P, 'f');
            tc.verifyEqual(Z == 4, LA > 0 & LB > 0);
        end

        function junctionPunctaEnriched(tc)
            [LA, LB, LT] = testColocContactZone3D.network();
            P = struct('distanceA', 0.25, 'distanceB', 0.15, 'mode', 'objects', 'nShuffles', 39);
            [C, O] = colocContactZone3D(struct('labels', LA, 'channel', 1), struct('labels', LB, 'channel', 2), ...
                struct('labels', LT, 'channel', 3), ones(60, 60), testColocContactZone3D.Sp, P, 'f', ...
                struct('rngSeed', 1));
            C = C{1}; O = O{1};
            tc.verifyEqual(C.nTest, 6);
            tc.verifyEqual(C.fracTestInZone, 1);
            tc.verifyLessThan(C.pMore, 0.05);
            tc.verifyGreaterThan(C.enrichment, 2);
            tc.verifyEqual(height(O), 6);
            tc.verifyEqual(O.distanceToA, repmat(0.2, 6, 1), 'AbsTol', 1e-9);
            tc.verifyEqual(O.distanceToB, repmat(0.1, 6, 1), 'AbsTol', 1e-9);
            tc.verifyEqual(O.testChannel, repmat(3, 6, 1));
        end

        function junctionIntensityEnriched(tc)
            [LA, LB, ~, junction] = testColocContactZone3D.network();
            I = ones(testColocContactZone3D.Sz);
            I(junction) = 10;
            P = struct('distanceA', 0.25, 'distanceB', 0.25, 'mode', 'intensity', 'nShuffles', 39, 'testChannel', 2);
            C = colocContactZone3D(struct('labels', LA), struct('labels', LB), I, ones(60, 60), ...
                testColocContactZone3D.Sp, P, 'f', struct('rngSeed', 2));
            C = C{1};
            tc.verifyGreaterThan(C.enrichment, 2);
            tc.verifyLessThan(C.pMore, 0.05);
            tc.verifyEqual(C.testChannel, 2);
        end

        function cellsSplitObjects(tc)
            [LA, LB, LT] = testColocContactZone3D.network();
            cid = ones(60, 60); cid(:, 31:60) = 2;   % extruded through Z
            P = struct('distanceA', 0.25, 'distanceB', 0.15, 'mode', 'objects', 'nShuffles', 0);
            % A slabs span both cells: each belongs to the cell with most voxels
            [C, O, Z] = colocContactZone3D(struct('labels', LA), struct('labels', LB), ...
                struct('labels', LT), cid, testColocContactZone3D.Sp, P, 'f');
            C = C{1}; O = O{1};
            tc.verifyEqual(sort(C.cellID), [1; 2]);
            tc.verifyEqual(C.nB(C.cellID == 1), 3);
            tc.verifyEqual(C.nB(C.cellID == 2), 3);
            tc.verifyEqual(C.nTest, [3; 3]);
            tc.verifyEqual(height(O), 6);
            tc.verifyTrue(all(Z(:) > 0));   % every voxel is in a cell
        end

        function noCellsIsOneWindow(tc)
            [LA, LB, LT] = testColocContactZone3D.network();
            P = struct('distanceA', 0.25, 'distanceB', 0.15, 'mode', 'objects', 'nShuffles', 0);
            C = colocContactZone3D(struct('labels', LA), struct('labels', LB), struct('labels', LT), ...
                [], testColocContactZone3D.Sp, P, 'f');
            tc.verifyEqual(height(C{1}), 1);
            tc.verifyEqual(C{1}.cellID, 0);
            tc.verifyEqual(C{1}.nA, 3);
        end

        function columnsAndLabels(tc)
            [LA, LB, LT] = testColocContactZone3D.network();
            P = struct('distanceA', 0.25, 'distanceB', 0.15, 'mode', 'objects', 'nShuffles', 0);
            % 5D inputs [nY nX 1 nZ nT] are accepted
            r5 = @(L) reshape(L, 60, 60, 1, 10);
            [C, O] = colocContactZone3D(struct('labels', r5(LA)), struct('labels', r5(LB)), ...
                struct('labels', r5(LT)), [], testColocContactZone3D.Sp, P, 'f', ...
                struct('labelColumns', struct('populationA', 'ER 3D', 'dimension', '3D')));
            C = C{1}; O = O{1};
            tc.verifyTrue(all(ismember({'cellVolume','zoneVolume','nearAOnlyVolume','nearBOnlyVolume', ...
                'populationA','dimension'}, C.Properties.VariableNames)));
            tc.verifyFalse(ismember('cellArea', C.Properties.VariableNames));
            tc.verifyTrue(ismember('volume', O.Properties.VariableNames));
            tc.verifyEqual(C.section, 0);
            tc.verifyEqual(O.section, zeros(6, 1));
            tc.verifyEqual(C.cellVolume, prod(testColocContactZone3D.Sz) * prod(testColocContactZone3D.Sp), 'RelTol', 1e-12);
            tc.verifyEqual(C.dimension, {'3D'});
        end

        function argumentErrors(tc)
            L = zeros(10, 10, 4); L(3:5, 3:5, 2) = 1;
            A = struct('labels', L);
            P = struct('distanceA', 0.1, 'distanceB', 0.1, 'mode', 'intensity', 'shuffle', 'test');
            tc.verifyError(@() colocContactZone3D(A, A, ones(10, 10, 4), [], [0.1 0.2], P, 'f'), ...
                'colocContactZone3D:shuffleTestIntensity');
            P.shuffle = 'partner';
            tc.verifyError(@() colocContactZone3D(A, struct('labels', zeros(10, 10, 5)), ones(10, 10, 4), [], [0.1 0.2], P, 'f'), ...
                'colocContactZone3D:size');
            P.mode = 'objects';
            tc.verifyError(@() colocContactZone3D(A, A, ones(10, 10, 4), [], [0.1 0.2], P, 'f'), ...
                'colocContactZone3D:test');
        end
    end
end
