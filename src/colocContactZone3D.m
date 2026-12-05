function [cellOut, objectOut, zoneOut] = colocContactZone3D(A, B, test, cellIDIn, spacing, params, code, opts)
%COLOCCONTACTZONE3D  Three-way contact-zone test on 3D populations: the
% volumetric counterpart of colocContactZone.
%
%   [cellOut, objectOut, zoneOut] = colocContactZone3D(A, B, test, ...
%       cellIDIn, spacing, params, code, opts)
%
% Same test and the same table layout as colocContactZone (see there for
% the meaning of every column), on label volumes with the anisotropic
% voxel spacing:
%   - the zone Z = voxels within distanceA of A AND within distanceB of B,
%     inside the cell VOLUME. Distances are true Euclidean distances in um
%     between voxel centres (exact separable transform: in-plane bwdist per
%     section, then the minimum over sections with the Z offset added; XY
%     voxels are assumed square, dx == dy, as after the app's resampling).
%   - areas become VOLUMES (um^3) and the columns are renamed so a 3D sheet
%     is never read as um^2: cellVolume, zoneVolume, nearAOnlyVolume,
%     nearBOnlyVolume (cell table) and volume (object table).
%     zoneFraction, fracTestAreaInZone and areaEnrichment keep their names:
%     they are volume ratios here.
%   - the shuffles re-place objects in X, Y and Z inside the cell volume
%     (shuffleObjectsInWindow with a 3D window).
%   - one result per cell per frame for the whole stack: outputs are
%     {1 x 1 x nT} and the section column is 0.
%   - objects are not passed as tables: every label of a volume is one
%     object, and it belongs to the cell holding most of its voxels
%     (objects with most voxels outside every cell take no part).
%
% INPUTS
%   A, B        - structs: .labels [nY nX nZ nT] (or [nY nX 1 nZ nT]) label
%                 volume, 0 = background; .channel, stamped as channelA /
%                 channelB (default 1 / 2).
%   test        - 'objects': struct as A (.labels; .channel stamped as
%                 testChannel). 'intensity': numeric [nY nX nZ nT] (or
%                 [nY nX 1 nZ nT]) volume of the test channel.
%   cellIDIn    - [nY nX cZ cT] (or [nY nX 1 cZ cT]) cell labels; cZ == 1
%                 is extruded through every section. [] = no cells: the
%                 whole stack is one window (cellID 0).
%   spacing     - [dx dy dz] um (or [dxy dz]).
%   params      - struct: .distanceA, .distanceB (um, >= 0), .mode
%                 ('objects' | 'intensity'), .nShuffles, .shuffle
%                 ('partner' default | 'test', objects only), .testChannel
%                 (intensity mode: stamped, default NaN).
%   code        - filename string stamped into every row.
%   opts        - (optional) struct: .dihedral, .rngSeed, .progressFcn
%                 @(fracDone, message) -> cancelled, .labelColumns.
%
% OUTPUTS
%   cellOut   - {1 x 1 x nT} tables, one row per cell.
%   objectOut - {1 x 1 x nT} tables, one row per test object (objects
%               mode; empty in intensity mode).
%   zoneOut   - [nY nX nZ nT] uint8 class volume: 0 outside the cells,
%               1 neither, 2 near A only, 3 near B only, 4 zone.
%
% See also: colocContactZone, colocObjectOverlap3D, shuffleObjectsInWindow

% copyright (c) Mark Fricker 2026-
% Department of Biology, University of Oxford
%
% Dec 2026 - original version (3D counterpart of colocContactZone)

if nargin < 8 || isempty(opts)
    opts = struct();
end
P = normaliseParams(params);
isObj = strcmp(P.mode, 'objects');
if ~isObj && strcmp(P.shuffle, 'test')
    error('colocContactZone3D:shuffleTestIntensity', ...
        'Shuffle ''test'' needs test objects; intensity mode shuffles the partner (B).');
end
if numel(spacing) == 2
    spacing = [spacing(1) spacing(1) spacing(2)];
end
spacing = double(spacing(:)).';
shOpts = struct('dihedral', isfield(opts,'dihedral') && ~isempty(opts.dihedral) && opts.dihedral);
progressFcn = [];
if isfield(opts, 'progressFcn'), progressFcn = opts.progressFcn; end
labelColumns = struct();
if isfield(opts, 'labelColumns') && isstruct(opts.labelColumns)
    labelColumns = opts.labelColumns;
end
if isfield(opts, 'rngSeed') && ~isempty(opts.rngSeed)
    prevState  = rng(opts.rngSeed);
    restoreRng = onCleanup(@() rng(prevState));
end

LA = asVolume(A.labels);
LB = asVolume(B.labels);
sz4 = size(LA, 1:4);
nY = sz4(1); nX = sz4(2); nZ = sz4(3); nT = sz4(4);
sz = [nY nX nZ];
if ~isequal(size(LB, 1:4), sz4)
    error('colocContactZone3D:size', 'A and B must be the same size.');
end
chA = fieldOr(A, 'channel', 1);
chB = fieldOr(B, 'channel', 2);
LT = [];  I = [];
if isObj
    if ~isstruct(test) || ~isfield(test, 'labels')
        error('colocContactZone3D:test', 'Objects mode needs test.labels.');
    end
    LT = asVolume(test.labels);
    if ~isequal(size(LT, 1:3), sz)
        error('colocContactZone3D:size', 'The test labels must be %d x %d x %d.', nY, nX, nZ);
    end
    chT = fieldOr(test, 'channel', NaN);
else
    I = asVolume(test);
    if ~isequal(size(I, 1:3), sz)
        error('colocContactZone3D:imageSize', 'The test volume must be %d x %d x %d.', nY, nX, nZ);
    end
    chT = P.testChannel;
end
Cv = [];
if ~isempty(cellIDIn)
    Cv = cellIDIn;
    if ndims(Cv) == 5
        Cv = reshape(Cv(:,:,1,:,:), size(Cv, 1), size(Cv, 2), size(Cv, 4), size(Cv, 5));
    end
    if size(Cv, 1) ~= nY || size(Cv, 2) ~= nX
        error('colocContactZone3D:cellSize', 'The cell labels must be %d x %d.', nY, nX);
    end
end

cellOut   = cell(1, 1, nT);
objectOut = cell(1, 1, nT);
zoneOut   = zeros(nY, nX, nZ, nT, 'uint8');

% (frame, cell) jobs
jobs = zeros(0, 2);
for iT = 1:nT
    if isempty(Cv)
        g = 0;
    else
        cid = cellVolume(Cv, iT, nZ);
        g = unique(cid(cid > 0));
    end
    jobs = [jobs; repmat(iT, numel(g), 1), double(g(:))]; %#ok<AGROW>
end
nJobs = size(jobs, 1);

iTDone = 0;
for iJob = 1:nJobs
    iT = jobs(iJob, 1); g = jobs(iJob, 2);
    if iT ~= iTDone       % objects of this frame and their cells, once
        cid = [];
        if ~isempty(Cv), cid = cellVolume(Cv, iT, nZ); end
        [pA, ~, gA] = objectsByCell(LA(:,:,:,iT), cid);
        [pB, ~, gB] = objectsByCell(LB(:,:,:,iT), cid);
        pT = cell(0, 1); idT = zeros(0, 1); gT = zeros(0, 1);
        if isObj, [pT, idT, gT] = objectsByCell(LT(:,:,:,min(size(LT, 4), iT)), cid); end
        Ic = [];
        if ~isObj, Ic = double(I(:,:,:,min(size(I, 4), iT))); end
        iTDone = iT;
    end
    if isempty(cid)
        window = true(sz);
    else
        window = cid == g;
    end
    meta = struct('code', code, 'chA', chA, 'chB', chB, 'chT', chT, 'iT', iT, 'g', g);
    [C, O, cls, lo, hi] = cellZone3D(pA(gA == g), pB(gB == g), pT(gT == g), idT(gT == g), ...
        Ic, window, sz, spacing, P, shOpts, meta);
    vol = zoneOut(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3), iT);
    vol(cls > 0) = cls(cls > 0);
    zoneOut(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3), iT) = vol;
    cellOut{1,1,iT}   = [cellOut{1,1,iT};   addLabels(C, labelColumns)];
    objectOut{1,1,iT} = [objectOut{1,1,iT}; addLabels(O, labelColumns)];
    if ~isempty(progressFcn)
        if progressFcn(iJob / nJobs, sprintf('3D contact zone: cell %d of %d', iJob, nJobs))
            return
        end
    end
end

end % colocContactZone3D


% =========================================================================
function [C, O, cls, lo, hi] = cellZone3D(pixA, pixB, pixT, idT, I, window, sz, spacing, P, shOpts, meta)
%CELLZONE3D  Single-cell worker -- see colocContactZone3D.
nA = numel(pixA);  nB = numel(pixB);  nTest = numel(pixT);
isObj = strcmp(P.mode, 'objects');
vox = prod(spacing);

% --- crop to the cell volume + all its objects ------------------------------
[rM, cM, zM] = ind2sub(sz, find(window));
[rO, cO, zO] = ind2sub(sz, cat(1, pixA{:}, pixB{:}, pixT{:}, zeros(0, 1)));
rr = [rM; rO]; cc = [cM; cO]; zz = [zM; zO];
if isempty(rr)
    rr = 1; cc = 1; zz = 1;
end
lo = max([1 1 1], [min(rr) min(cc) min(zz)] - 1);
hi = min(sz,      [max(rr) max(cc) max(zz)] + 1);
szc = hi - lo + 1;
toCrop = @(idx) cropIdx(idx, sz, lo, szc);
cpA = cellfun(toCrop, pixA, 'UniformOutput', false);
cpB = cellfun(toCrop, pixB, 'UniformOutput', false);
cpT = cellfun(toCrop, pixT, 'UniformOutput', false);
win = window(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3));
if ~isempty(I), I = I(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)); end

DA = edt3(maskFrom(cpA, szc), spacing);
DB = edt3(maskFrom(cpB, szc), spacing);
nearA = DA <= P.distanceA;
nearB = DB <= P.distanceB;
Z = nearA & nearB & win;

cls = zeros(szc, 'uint8');
cls(win) = 1;
cls(win & nearA & ~nearB) = 2;
cls(win & nearB & ~nearA) = 3;
cls(Z) = 4;

cellVol  = nnz(win) * vox;
zoneVol  = nnz(Z) * vox;
zoneFrac = nnz(Z) / max(nnz(win), 1);
if ~any(win(:)), zoneFrac = NaN; end

% --- observed statistic + per-object rows ----------------------------------
c = struct('fracTestInZone', NaN, 'fracTestAreaInZone', NaN, 'areaEnrichment', NaN, ...
    'meanZone', NaN, 'meanNearAOnly', NaN, 'meanNearBOnly', NaN, 'meanNeither', NaN, ...
    'meanOutsideZone', NaN, 'fracSignalInZone', NaN);
O = table.empty;
if isObj
    volT = reshape(cellfun(@numel, cpT), [], 1) * vox;
    fracIn = reshape(cellfun(@(x) mean(Z(x)), cpT), [], 1);
    dA = reshape(cellfun(@(x) min(DA(x)), cpT), [], 1);
    dB = reshape(cellfun(@(x) min(DB(x)), cpT), [], 1);
    dA(isinf(dA)) = NaN;   % no A / B in the cell
    dB(isinf(dB)) = NaN;
    inZ = double(fracIn > 0);
    if nTest > 0
        c.fracTestInZone = mean(inZ);
        allT = cat(1, cpT{:});
        c.fracTestAreaInZone = mean(Z(allT));
        c.areaEnrichment = c.fracTestAreaInZone / zoneFrac;
    end
    stat = c.fracTestInZone;
    n = nTest;
    O = table(repmat({meta.code}, n, 1), repmat(meta.chA, n, 1), repmat(meta.chB, n, 1), ...
        repmat(meta.chT, n, 1), zeros(n, 1), repmat(meta.iT, n, 1), ...
        repmat(meta.g, n, 1), reshape(idT, [], 1), volT, fracIn, inZ, dA, dB, ...
        'VariableNames', {'filename','channelA','channelB','testChannel','section','frame', ...
        'cellID','organelleID','volume','fracInZone','inContactZone','distanceToA','distanceToB'});
else
    ok = win & ~isnan(I);
    c.meanZone        = safeMean(I(Z & ok));
    c.meanNearAOnly   = safeMean(I(cls == 2 & ok));
    c.meanNearBOnly   = safeMean(I(cls == 3 & ok));
    c.meanNeither     = safeMean(I(cls == 1 & ok));
    c.meanOutsideZone = safeMean(I(ok & ~Z));
    tot = sum(I(ok));
    if tot ~= 0, c.fracSignalInZone = sum(I(Z & ok)) / tot; end
    stat = c.meanZone / c.meanOutsideZone;
end

% --- shuffle test ------------------------------------------------------------
[nullMean, pMore, pLess, fbFrac] = deal(NaN);
movers = cpB;
if strcmp(P.shuffle, 'test'), movers = cpT; end
canShuffle = P.nShuffles > 0 && ~isnan(stat) && ~isempty(movers) && any(win(:)) ...
    && nA > 0 && nB > 0 && (~isObj || nTest > 0);
if canShuffle
    sims = nan(P.nShuffles, 1);
    nFb = 0;
    for s = 1:P.nShuffles
        [placed, fb] = shuffleObjectsInWindow(movers, win, shOpts);
        nFb = nFb + nnz(fb);
        if strcmp(P.shuffle, 'test')
            Zs = Z;
            cpTs = placed;
        else
            Zs = nearA & (edt3(maskFrom(placed, szc), spacing) <= P.distanceB) & win;
            cpTs = cpT;
        end
        if isObj
            sims(s) = mean(cellfun(@(x) any(Zs(x)), cpTs));
        else
            ok = win & ~isnan(I);
            sims(s) = safeMean(I(Zs & ok)) / safeMean(I(ok & ~Zs));
        end
    end
    sims = sims(~isnan(sims));
    if ~isempty(sims)
        nullMean = mean(sims);
        pMore = (1 + sum(sims >= stat)) / (numel(sims) + 1);
        pLess = (1 + sum(sims <= stat)) / (numel(sims) + 1);
    end
    fbFrac = nFb / (P.nShuffles * numel(movers));
end
if isObj
    enrichment = stat / nullMean;
else
    enrichment = stat;
end

nTestCol = NaN;
if isObj, nTestCol = nTest; end
C = table({meta.code}, meta.chA, meta.chB, meta.chT, 0, meta.iT, meta.g, ...
    {P.mode}, {P.shuffle}, P.distanceA, P.distanceB, nA, nB, nTestCol, ...
    cellVol, zoneVol, zoneFrac, nnz(cls == 2) * vox, nnz(cls == 3) * vox, ...
    'VariableNames', {'filename','channelA','channelB','testChannel','section','frame', ...
    'cellID','mode','shuffle','distanceA','distanceB','nA','nB','nTest', ...
    'cellVolume','zoneVolume','zoneFraction','nearAOnlyVolume','nearBOnlyVolume'});
for f = fieldnames(c)'
    C.(f{1}) = c.(f{1});
end
C.statistic         = stat;
C.statisticNullMean = nullMean;
C.enrichment        = enrichment;
C.pMore             = pMore;
C.pLess             = pLess;
C.fallbackFraction  = fbFrac;
C.nShuffles         = P.nShuffles;
end % cellZone3D


% =========================================================================
function D = edt3(M, spacing)
% exact anisotropic Euclidean distance (um) from every voxel to the nearest
% true voxel of M: the in-plane distance of every section holding M, then
% the minimum over those sections of (in-plane distance)^2 + (Z offset *
% dz)^2. Inf everywhere when M is empty (so "near" is never true).
sz = size(M, 1:3);
D = inf(sz);
ks = find(reshape(any(any(M, 1), 2), 1, []));
if isempty(ks), return, end
z = reshape(1:sz(3), 1, 1, []);
for k = ks
    d2 = (double(bwdist(M(:,:,k))) * spacing(1)).^2;
    D = min(D, d2 + ((z - k) * spacing(3)).^2);
end
D = sqrt(D);
end

function [pix, ids, g] = objectsByCell(L, cid)
% voxel lists and label values of every object, and the cell holding most
% of its voxels (0 = outside every cell; all 0 without cell labels)
idx = label2idx(L);
ids = reshape(find(~cellfun(@isempty, idx)), [], 1);
pix = cellfun(@(x) double(x(:)), reshape(idx(ids), [], 1), 'UniformOutput', false);
g = zeros(numel(ids), 1);
if isempty(cid), return, end
for k = 1:numel(ids)
    v = cid(pix{k});
    v = v(v > 0);
    if ~isempty(v), g(k) = mode(v); end
end
end

function cid = cellVolume(Cv, iT, nZ)
% the cell labels of frame iT as [nY nX nZ] (a single plane is extruded)
c = Cv(:,:,:,min(size(Cv, 4), iT));
if size(c, 3) == 1
    c = repmat(c, 1, 1, nZ);
elseif size(c, 3) ~= nZ
    error('colocContactZone3D:cellSections', 'The cell labels have %d sections, the volume %d.', size(c, 3), nZ);
end
cid = double(c);
end

function V = asVolume(V)
% [nY nX 1 nZ nT] -> [nY nX nZ nT]
if ndims(V) == 5 || (ndims(V) == 4 && size(V, 3) == 1)
    s = size(V, 1:5);
    V = reshape(V, s(1), s(2), s(4), s(5));
end
end

function v = fieldOr(S, f, default)
v = default;
if isfield(S, f) && ~isempty(S.(f)), v = double(S.(f)); end
end

function P = normaliseParams(p)
P = struct('distanceA', 0, 'distanceB', 0, 'mode', 'objects', 'testChannel', NaN, ...
    'nShuffles', 0, 'shuffle', 'partner');
for f = fieldnames(p)'
    if isfield(P, f{1}), P.(f{1}) = p.(f{1}); end
end
P.mode    = lower(char(P.mode));
P.shuffle = lower(char(P.shuffle));
if ~ismember(P.mode, {'objects', 'intensity'})
    error('colocContactZone3D:mode', 'params.mode must be ''objects'' or ''intensity''.');
end
if ~ismember(P.shuffle, {'partner', 'test'})
    error('colocContactZone3D:shuffle', 'params.shuffle must be ''partner'' or ''test''.');
end
if P.distanceA < 0 || P.distanceB < 0
    error('colocContactZone3D:distance', 'Distances must be >= 0.');
end
P.distanceA = double(P.distanceA);
P.distanceB = double(P.distanceB);
P.nShuffles = double(P.nShuffles);
P.testChannel = double(P.testChannel);
end

function c = cropIdx(idx, sz, lo, szc)
[r, cc, z] = ind2sub(sz, idx);
c = sub2ind(szc, r - lo(1) + 1, cc - lo(2) + 1, z - lo(3) + 1);
end

function M = maskFrom(cp, sz)
M = false(sz);
M(cat(1, cp{:}, zeros(0, 1))) = true;
end

function m = safeMean(x)
if isempty(x), m = NaN; else, m = mean(x); end
end

function T = addLabels(T, labels)
if ~istable(T) || width(T) == 0
    return
end
n = height(T);
for f = fieldnames(labels)'
    val = labels.(f{1});
    if ischar(val) || isstring(val)
        T.(f{1}) = repmat({char(val)}, n, 1);
    else
        T.(f{1}) = repmat(double(val), n, 1);
    end
end
end
