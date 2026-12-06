classdef testColocErOverlapBreakdown3D < matlab.unittest.TestCase
%TESTCOLOCEROVERLAPBREAKDOWN3D  Unit tests for colocErOverlapBreakdown3D
% (tubule / cisterna split of organelle overlap with the whole ER 3D).
%
% USAGE
%   results = runtests('tests/testColocErOverlapBreakdown3D');
%
% COVERAGE
%   Organelle on a tubule and on a cisterna: volumes, partners, summary - 1 test
%   No cisternae: columns NaN                                            - 1 test
%
% REQUIREMENTS: OrganelleDistances_sandbox/src (shuffleObjectsInWindow),
% added automatically if found next to this repo.

    properties (Constant)
        Sp = [0.1 0.1 0.3]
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
        function [O, S, LB, LC] = scene()
            % ER: a tubule line (row 10, z 3) joined to a cisterna block;
            % organelle 1 on the tubule, organelle 2 on the cisterna
            sz = [30 30 1 6];
            sk = false(sz);
            sk(10, 3:20, 1, 3) = true;               % tubule centreline
            LC = zeros(sz);
            LC(8:12, 20:25, 1, 2:4) = 1;            % one cisterna
            LA = uint32(bwlabeln(squeeze(sk | LC > 0), 26));
            LA = reshape(LA, sz);
            LB = zeros(sz);
            LB(9:11, 5:7, 1, 2:4) = 1;              % on the tubule (3 voxels)
            LB(9:11, 22:23, 1, 3) = 2;              % inside the cisterna (6 voxels)
            ms = cell(2, 1, 1);
            ms{1} = table(1, 0, 'VariableNames', {'objectID','cellID'});
            ms{2} = table([1;2], [0;0], 'VariableNames', {'objectID','cellID'});
            [Oc, ~, Sc] = colocObjectOverlap3D(cat(3, LA, uint32(LB)), ms, [], 1, 2, ...
                testColocErOverlapBreakdown3D.Sp, 0.2, 0, 'f');
            O = Oc; S = Sc;
        end
    end

    methods (Test)
        function tubuleAndCisterna(tc)
            [O, S, LB, LC] = testColocErOverlapBreakdown3D.scene();
            [O, S] = colocErOverlapBreakdown3D(O, S, LB, LC, [], testColocErOverlapBreakdown3D.Sp);
            T = O{1};
            vox = prod(testColocErOverlapBreakdown3D.Sp);
            b1 = strcmp(T.population, 'B') & T.organelleID == 1;
            b2 = strcmp(T.population, 'B') & T.organelleID == 2;
            tc.verifyEqual(T.overlapVolumeCisternae(b1), 0, 'AbsTol', 1e-12);
            tc.verifyEqual(T.overlapVolumeTubules(b1), 3 * vox, 'AbsTol', 1e-12);
            tc.verifyEqual(T.overlapVolumeCisternae(b2), 6 * vox, 'AbsTol', 1e-12);
            tc.verifyEqual(T.overlapVolumeTubules(b2), 0, 'AbsTol', 1e-12);
            tc.verifyEqual(T.nPartnersCisternae([find(b1) find(b2)]), [0; 1]);
            tc.verifyTrue(all(isnan(T.overlapVolumeTubules(strcmp(T.population, 'A')))));
            % tubules + cisternae = overlapVolume
            tc.verifyEqual(T.overlapVolumeTubules(b1 | b2) + T.overlapVolumeCisternae(b1 | b2), ...
                T.overlapVolume(b1 | b2), 'AbsTol', 1e-12);
            tc.verifyEqual(S{1}.nCisternae, 1);
            tc.verifyEqual(S{1}.fracBOverlappingTubules, 0.5);
            tc.verifyEqual(S{1}.fracBOverlappingCisternae, 0.5);
        end

        function noCisternae(tc)
            [O, S, LB] = testColocErOverlapBreakdown3D.scene();
            [O, S] = colocErOverlapBreakdown3D(O, S, LB, [], [], testColocErOverlapBreakdown3D.Sp);
            tc.verifyTrue(all(isnan(O{1}.overlapVolumeCisternae)));
            tc.verifyTrue(isnan(S{1}.nCisternae));
        end
    end
end
