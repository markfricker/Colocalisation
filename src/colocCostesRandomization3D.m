function [pValue, robs, rNull] = colocCostesRandomization3D(ch1, ch2, mask, nIterations, blockSize, rngSeed, smoothSigma)
%COLOCCOSTESRANDOMIZATION3D  Costes' randomisation test on a volume.
%
%   [pValue, robs, rNull] = colocCostesRandomization3D(ch1, ch2, mask, ...
%       nIterations, blockSize, rngSeed, smoothSigma)
%
% The 3D form of colocCostesRandomization (read that first): channel 2 is
% cut into blocks of BLOCKSIZE(1) x BLOCKSIZE(1) pixels x BLOCKSIZE(2)
% sections, anchored at the mask's bounding box; blocks lying wholly
% inside the mask are permuted among each other, the remaining in-mask
% voxels individually among themselves, nothing from outside the mask is
% swapped in. Each shuffled channel 2 is Gaussian-smoothed in 3D (sigma
% SMOOTHSIGMA = [xy z] voxels, default BLOCKSIZE), normalised to the mask,
% and Pearson's r recomputed against the unshuffled channel 1.
%
% The z block should span about the axial PSF FWHM in sections, as the xy
% block spans the lateral FWHM in pixels: in a stack the axial PSF is
% usually several sections long, and a 1-section block would leave the
% axial correlation intact across the shuffle and make p too small.
%
% INPUTS
%   ch1, ch2    - equal-size [nY nX nZ] numeric volumes.
%   mask        - (optional) logical, same size. Default: all finite voxels.
%   nIterations - number of block-randomisations (default 100).
%   blockSize   - [bXY bZ] block edge in pixels and in sections (a scalar
%                 is used for both). bXY <= min(nY, nX), bZ <= nZ.
%   rngSeed     - (optional) seed; the global RNG state is restored after.
%   smoothSigma - (optional) [sXY sZ] Gaussian sigma in voxels for each
%                 shuffled channel 2; default blockSize; 0 = no smoothing.
%
% OUTPUTS
%   pValue - fraction of randomised r >= the observed r (NaN when fewer
%            than two blocks fit inside the mask).
%   robs   - the observed Pearson's r.
%   rNull  - [nIterations x 1] randomised r.
%
% REFERENCES
%   Costes SV et al. (2004) Biophys J 86:3993-4003.

if nargin < 3 || isempty(mask)
    mask = true(size(ch1));
end
if nargin < 4 || isempty(nIterations)
    nIterations = 100;
end
if nargin < 5 || isempty(blockSize)
    blockSize = 3;
end
if isscalar(blockSize), blockSize = [blockSize blockSize]; end
b  = blockSize(1);
bz = blockSize(2);
if nargin < 7 || isempty(smoothSigma)
    smoothSigma = blockSize;
end
if isscalar(smoothSigma), smoothSigma = [smoothSigma smoothSigma]; end

[nY, nX, nZ] = size(ch1);
if b > min(nY, nX) || bz > nZ
    error('colocCostesRandomization3D:blockTooLarge', ...
        'blockSize [%d %d] must be <= [min(nY,nX) nZ] = [%d %d].', b, bz, min(nY, nX), nZ);
end

if nargin >= 6 && ~isempty(rngSeed)
    prevState = rng(rngSeed);
    restoreRng = onCleanup(@() rng(prevState));
end

mask = mask & isfinite(ch1) & isfinite(ch2);
robs = colocPearson(ch1, ch2, mask);

rNull = nan(nIterations, 1);
pValue = NaN;
if ~any(mask, 'all')
    return
end

% block grid anchored at the mask's bounding box
[mr, mc, mz] = ind2sub([nY nX nZ], find(mask));
r0 = min(mr);  c0 = min(mc);  z0 = min(mz);
nBy = floor((max(mr) - r0 + 1) / b);
nBx = floor((max(mc) - c0 + 1) / b);
nBz = floor((max(mz) - z0 + 1) / bz);

insideTiles = [];
pixIdx = zeros(b * b * bz, 0);
if nBy > 0 && nBx > 0 && nBz > 0
    [rowIdx, colIdx, zIdx] = ndgrid(r0:r0+nBy*b-1, c0:c0+nBx*b-1, z0:z0+nBz*bz-1);
    tileIdx = ((ceil((zIdx - z0 + 1) / bz) - 1) * nBx + (ceil((colIdx - c0 + 1) / b) - 1)) * nBy ...
        + ceil((rowIdx - r0 + 1) / b);
    linCore = sub2ind([nY nX nZ], rowIdx(:), colIdx(:), zIdx(:));
    nTiles = nBy * nBx * nBz;
    tileInside = accumarray(tileIdx(:), double(mask(linCore)), [nTiles 1]) == b * b * bz;
    insideTiles = find(tileInside);
    % pixIdx(:, j) = voxels of tile insideTiles(j), in the same
    % within-tile order for every tile (stable sort)
    [~, sortOrder] = sort(tileIdx(:));
    pixByTile = reshape(linCore(sortOrder), b * b * bz, nTiles);
    pixIdx = pixByTile(:, insideTiles);
end

if numel(insideTiles) < 2
    return
end

edgeMask = mask;
edgeMask(pixIdx) = false;
edgeIdx = find(edgeMask);

ch2 = double(ch2);
smoothOn = any(smoothSigma > 0);
if smoothOn
    sg = max([smoothSigma(1) smoothSigma(1) smoothSigma(2)], 0.01);   % imgaussfilt3 needs > 0
    maskSmooth = imgaussfilt3(double(mask), sg);
end
for iIter = 1:nIterations
    ch2Shuf = ch2;
    order = randperm(numel(insideTiles));
    ch2Shuf(pixIdx) = ch2(pixIdx(:, order));
    ch2Shuf(edgeIdx) = ch2(edgeIdx(randperm(numel(edgeIdx))));
    if smoothOn
        ch2Shuf(~mask) = 0;
        smoothed = imgaussfilt3(ch2Shuf, sg) ./ maskSmooth;
        ch2Shuf(mask) = smoothed(mask);
    end
    rNull(iIter) = colocPearson(ch1, ch2Shuf, mask);
end

pValue = mean(rNull >= robs);

end % colocCostesRandomization3D
