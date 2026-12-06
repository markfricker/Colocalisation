function [objectOut, summaryOut] = colocErOverlapBreakdown3D(objectOut, summaryOut, labelsB, cisternaeLabel, cellIDIn, spacing)
%COLOCEROVERLAPBREAKDOWN3D  Split each organelle's overlap with the whole
% ER 3D into the part on tubules and the part on cisternae: the volumetric
% counterpart of colocErOverlapBreakdown.
%
%   [objectOut, summaryOut] = colocErOverlapBreakdown3D(objectOut, ...
%       summaryOut, labelsB, cisternaeLabel, cellIDIn, spacing)
%
% With the whole ER 3D (skeleton OR cisternae, connected pieces) as
% population A of colocObjectOverlap3D, the run no longer knows which part
% of the network an organelle sits on. This adds it back as columns, by
% voxel lookups only (no shuffles, no distance transforms).
%
% There are no stream columns: ER 3D cisternae have no optical-flow speeds.
%
% INPUTS
%   objectOut, summaryOut - {1 x 1 x nT} outputs of colocObjectOverlap3D
%                    with A = whole ER 3D, B = organelles (B rows:
%                    organelleID = label value in labelsB, overlapVolume).
%   labelsB        - [nY nX 1 nZ nT] organelle labels the run used.
%   cisternaeLabel - [nY nX 1 nZ nT] ER 3D cisterna labels (0 = none), or
%                    [] when cisternae were not segmented -> columns NaN.
%   cellIDIn       - [nY nX cC cZ cT] cell labels as given to
%                    colocObjectOverlap3D (plane 1 used), or [] (no cells).
%                    Only used to count the cisternae of each cell (a
%                    cisterna belongs to the cell holding most of its voxels).
%   spacing        - [dx dy dz] um (or [dxy dz]).
%
% OUTPUTS
%   objectOut  - organelle (B) rows gain (ER (A) rows get NaN):
%                  overlapVolumeCisternae (um^3): organelle voxels on a
%                    cisterna, capped at overlapVolume;
%                  overlapVolumeTubules (um^3): overlapVolume minus
%                    overlapVolumeCisternae (organelle voxels on the
%                    skeleton outside cisternae);
%                  nPartnersCisternae: cisternae the organelle overlaps.
%   summaryOut - per cell: nCisternae, fracBOverlappingTubules,
%                fracBOverlappingCisternae.
%
% See also: colocErOverlapBreakdown, colocObjectOverlap3D

% copyright (c) Mark Fricker 2026-
% Department of Biology, University of Oxford
%
% Dec 2026 - original version (3D counterpart of colocErOverlapBreakdown)

if numel(spacing) == 2
    spacing = [spacing(1) spacing(1) spacing(2)];
end
vox = prod(double(spacing(1:3)));
haveCis = ~isempty(cisternaeLabel) && any(cisternaeLabel(:));
s = size(labelsB, 1:5);
nY = s(1); nX = s(2); nZ = s(4);
nT = size(objectOut, 3);

for iT = 1:nT
    O = objectOut{1, 1, iT};
    if ~istable(O) || isempty(O)
        continue
    end
    n = height(O);
    [ovT, ovC, nPC] = deal(nan(n, 1));
    cisCell = zeros(0, 1);          % majority cell of each cisterna label
    if haveCis
        LC = double(reshape(cisternaeLabel(:,:,1,:,min(iT, size(cisternaeLabel, 5))), nY, nX, nZ));
        LB = double(reshape(labelsB(:,:,1,:,min(iT, s(5))), nY, nX, nZ));
        idxB = label2idx(LB);
        isB = find(strcmp(O.population, 'B'));
        for k = reshape(isB, 1, [])
            id = O.organelleID(k);
            if id < 1 || id > numel(idxB) || isempty(idxB{id}), continue, end
            lab = LC(idxB{id});
            lab = lab(lab > 0);
            ovC(k) = min(numel(lab) * vox, O.overlapVolume(k));
            ovT(k) = max(0, O.overlapVolume(k) - ovC(k));
            nPC(k) = numel(unique(lab));
        end
        cisCell = cisternaCells(LC, cellIDIn, iT, nY, nX, nZ);
    end
    O.overlapVolumeTubules   = ovT;
    O.overlapVolumeCisternae = ovC;
    O.nPartnersCisternae     = nPC;
    objectOut{1, 1, iT} = O;

    S = summaryOut{1, 1, iT};
    if ~istable(S) || isempty(S)
        continue
    end
    m = height(S);
    [nCis, fT, fC] = deal(nan(m, 1));
    if haveCis
        for i = 1:m
            g = S.cellID(i);
            nCis(i) = nnz(cisCell == g);
            b = strcmp(O.population, 'B') & O.cellID == g;
            if any(b)
                fT(i) = mean(ovT(b) > 0);
                fC(i) = mean(ovC(b) > 0);
            end
        end
    end
    S.nCisternae                = nCis;
    S.fracBOverlappingTubules   = fT;
    S.fracBOverlappingCisternae = fC;
    summaryOut{1, 1, iT} = S;
end
end % colocErOverlapBreakdown3D


% =========================================================================
function g = cisternaCells(LC, cellIDIn, iT, nY, nX, nZ)
% majority cell of each cisterna label present (0 without cells)
idx = label2idx(LC);
idx = idx(~cellfun(@isempty, idx));
g = zeros(numel(idx), 1);
if isempty(cellIDIn)
    return
end
[~, ~, ~, cZ, cT] = size(cellIDIn);
cid = double(reshape(cellIDIn(:,:,1,:,min(cT, iT)), nY, nX, cZ));
if cZ == 1
    cid = repmat(cid, 1, 1, nZ);
end
for k = 1:numel(idx)
    v = cid(idx{k});
    v = v(v > 0);
    if ~isempty(v), g(k) = mode(v); end
end
end
