function [objectOut, summaryOut] = colocErOverlapBreakdown(objectOut, summaryOut, statsB, chB, cisternaeObj, chA, cellIDIn, calibration, erBodies)
%COLOCEROVERLAPBREAKDOWN  Split each organelle's overlap with the whole ER
% (colocErObjects as population A) into the part on tubules, on cisternae,
% on stream cisternae and on ER bodies.
%
%   [objectOut, summaryOut] = colocErOverlapBreakdown(objectOut, summaryOut, ...
%       statsB, chB, cisternaeObj, chA, cellIDIn, calibration)
%   [...] = colocErOverlapBreakdown(..., erBodies)
%
% With the ER as one combined object, colocObjectOverlap no longer knows
% which part of the network an organelle sits on. This adds it back as
% columns. It only looks up pixels (no shuffles, no distance transforms),
% so it is cheap: when the streams threshold changes, call it again on the
% stored outputs to refresh the stream columns instead of re-running
% colocObjectOverlap. Existing breakdown columns are overwritten.
%
% INPUTS
%   objectOut, summaryOut - {1 x nZ x nT} outputs of colocObjectOverlap with
%                    A = colocErObjects, B = organelles.
%   statsB         - {nCb x nZ x nT} organelle stats tables (population B;
%                    organellePixelIdxList, organelleID, cellID).
%   chB            - channel slot of statsB.
%   cisternaeObj   - {nC x nZ x nT} cisternae tables from
%                    colocCisternaeObjects(..., 'all', thr) (needs
%                    organellePixelIdxList, cellID, isStream;
%                    cisternaeSpeedMax when optical flow was run), or {}
%                    when no cisternae analysis was run -> columns NaN.
%   chA            - ER channel (slot of cisternaeObj, plane of cellIDIn).
%   cellIDIn       - [nY x nX x cC x cZ x cT] cell label image; overlap is
%                    counted inside the organelle's own cell, as in
%                    colocObjectOverlap.
%   calibration    - microns per pixel.
%   erBodies       - (optional) [nY x nX x bC x bZ x bT] logical ER bodies
%                    image (first plane used), as added to the whole ER by
%                    the caller; omitted or [] -> body columns NaN and
%                    the split is tubules / cisternae only.
%
% OUTPUTS
%   The overlap is split into four exclusive parts that sum to overlapArea
%   (um^2): ER bodies, stream cisternae, other cisternae, tubules. A pixel
%   on an ER body counts as body even where it is also on a cisterna
%   (AnalyzER's cisternae step adds the bodies back to the cisternae); a
%   cisterna pixel off the bodies is stream or cisterna by its cisterna's
%   isStream; the rest is tubule (with the ER skeleton as the tubules,
%   skeleton pixels x pixel area, i.e. centreline length x one pixel).
%   objectOut  - organelle (B) rows gain (ER (A) rows get NaN):
%                threshold-free
%                  overlapAreaTubules, overlapAreaBodies, nPartnersBodies
%                  (8-connected bodies), maxOverlapPartnerCisternaeSpeedMax
%                  (fastest overlapping cisterna, stream or not: redo the
%                  stream split at any threshold)
%                depend on the streams threshold
%                  overlapAreaCisternae, nPartnersCisternae (non-stream
%                  cisternae), overlapAreaStream, nPartnersStream
%   summaryOut - per cell: nBodies, fracBOverlappingTubules,
%                fracBOverlappingBodies (threshold-free); nCisternae
%                (non-stream), nStreams, fracBOverlappingCisternae,
%                fracBOverlappingStream (threshold-dependent).

if nargin < 9
    erBodies = [];
end
haveCis = ~isempty(cisternaeObj);
haveBod = ~isempty(erBodies);
if haveBod
    [~, ~, ~, bZ, bT] = size(erBodies);
end
[~, nZ, nT] = size(objectOut);
[nY, nX, cC, cZ, cT] = size(cellIDIn);
cal2 = calibration^2;

for iT = 1:nT
    for iZ = 1:nZ
        O = objectOut{1, iZ, iT};
        if ~istable(O) || isempty(O)
            continue
        end
        n = height(O);
        [ovT, ovC, ovS, nPC, nPS, vMax, ovB, nPB] = deal(nan(n, 1));
        SC = slot(cisternaeObj, chA, iZ, iT);
        LC = zeros(nY, nX);                 % row of SC at each cisterna pixel
        isS = false(height(SC), 1);
        speed = nan(height(SC), 1);
        if ~isempty(SC)
            for k = 1:height(SC)
                LC(SC.organellePixelIdxList{k}) = k;
            end
            isS = SC.isStream == 1;
            if ismember('cisternaeSpeedMax', SC.Properties.VariableNames)
                speed = double(SC.cisternaeSpeedMax);
            end
        end
        cellPlane = cellIDIn(:,:, min(cC,chA), min(cZ,iZ), min(cT,iT));
        LB = zeros(nY, nX);                 % ER body label at each body pixel
        if haveBod
            bwB = logical(erBodies(:,:,1, min(bZ,iZ), min(bT,iT)));
            if isequal(size(bwB), [nY nX])
                LB = bwlabel(bwB, 8);
            end
        end

        if haveCis || haveBod
            isB = find(strcmp(O.population, 'B'));
            SB = slot(statsB, chB, iZ, iT);
            [pix, inRun] = matchedPixels(SB, O(isB, :));
            for k = 1:numel(pix)
                row = isB(inRun(k));
                p = pix{k}(cellPlane(pix{k}) == O.cellID(row));
                labB = LB(p);               % a body pixel counts as body,
                onB = labB > 0;             % even inside a cisterna
                labB = labB(onB);
                nB = numel(labB);
                lab = LC(p);
                lab = lab(lab > 0 & ~onB);  % cisterna pixels off the bodies
                nC = numel(lab);            % stream + non-stream
                if haveCis
                    partners = unique(lab);
                    nS = nnz(isS(lab));
                    ovC(row) = (nC - nS) * cal2;
                    ovS(row) = nS * cal2;
                    nPC(row) = nnz(~isS(partners));
                    nPS(row) = nnz(isS(partners));
                    if ~isempty(partners)
                        vMax(row) = max(speed(partners));
                    end
                end
                if haveBod
                    ovB(row) = nB * cal2;
                    nPB(row) = numel(unique(labB));
                end
                ovT(row) = max(0, round(O.overlapArea(row) / cal2) - nC - nB) * cal2;
            end
        end
        O.overlapAreaTubules                 = ovT;
        O.overlapAreaCisternae               = ovC;
        O.nPartnersCisternae                 = nPC;
        O.maxOverlapPartnerCisternaeSpeedMax = vMax;
        O.overlapAreaStream                  = ovS;
        O.nPartnersStream                    = nPS;
        O.overlapAreaBodies                  = ovB;
        O.nPartnersBodies                    = nPB;
        objectOut{1, iZ, iT} = O;

        S = summaryOut{1, iZ, iT};
        if ~istable(S) || isempty(S)
            continue
        end
        m = height(S);
        [nCis, nStr, fT, fC, fS, nBod, fB] = deal(nan(m, 1));
        for i = 1:m
            g = S.cellID(i);
            b = strcmp(O.population, 'B') & O.cellID == g;
            if haveCis
                if ~isempty(SC)
                    inG = SC.cellID == g;
                    nCis(i) = nnz(inG & ~isS);   % non-stream, as overlapAreaCisternae
                    nStr(i) = nnz(inG & isS);
                else
                    [nCis(i), nStr(i)] = deal(0);
                end
                if any(b)
                    fC(i) = mean(ovC(b) > 0);
                    fS(i) = mean(ovS(b) > 0);
                end
            end
            if haveBod
                nBod(i) = numel(unique(LB(LB > 0 & cellPlane == g)));
                if any(b)
                    fB(i) = mean(ovB(b) > 0);
                end
            end
            if (haveCis || haveBod) && any(b)
                fT(i) = mean(ovT(b) > 0);
            end
        end
        S.nCisternae                = nCis;
        S.fracBOverlappingTubules   = fT;
        S.fracBOverlappingCisternae = fC;
        S.nStreams                  = nStr;
        S.fracBOverlappingStream    = fS;
        S.nBodies                   = nBod;
        S.fracBOverlappingBodies    = fB;
        summaryOut{1, iZ, iT} = S;
    end
end
end % colocErOverlapBreakdown


% =========================================================================
function S = slot(stats, ch, iZ, iT)
S = table.empty;
if iscell(stats) && ~isempty(stats) && ch <= size(stats, 1)
    S = stats{ch, min(iZ, size(stats, 2)), min(iT, size(stats, 3))};
end
if ~istable(S)
    S = table.empty;
end
end

function [pix, inRun] = matchedPixels(S, O)
% pixel lists of the rows of S that appear in O (same cellID + organelleID);
% inRun(k) = row of O
pix = {}; inRun = [];
if isempty(S) || isempty(O) || ~all(ismember({'cellID','organelleID','organellePixelIdxList'}, S.Properties.VariableNames))
    return
end
[tf, loc] = ismember([double(S.cellID) double(S.organelleID)], [double(O.cellID) double(O.organelleID)], 'rows');
rows  = find(tf & ~cellfun(@isempty, S.organellePixelIdxList));
inRun = loc(rows);
pix   = cellfun(@(x) double(x(:)), S.organellePixelIdxList(rows), 'UniformOutput', false);
end
