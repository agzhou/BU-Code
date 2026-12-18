% Description: Find the voxels that make up the "lumen" of a vessel: every voxel
% of a 3D volume whose center is within the vessel's radius of its centerline,
% together with where along the vessel each one lies. The radius can be one value
% or vary along the vessel. Purely geometric (no image intensities are used), and
% works for voxels of any shape.
%
% Use it to get the voxels to average over (e.g. a time series or a phase) at
% each position along a vessel:
%   [lumenIdx, lumenArcMm] = lumenVoxels(vessel.coordsDim123, voxelSizeMm, radiusMm, size(vol));
%   bin = discretize(lumenArcMm, 0:0.25:max(lumenArcMm) + 0.25);
%   signalAlongVessel = mean(data(lumenIdx(bin == 3), :), 1) % data: [numel(vol), time]
%
% Inputs:
%   pathVox: [m, 3] centerline, ordered from one end of the vessel to the other.
%       Grid coordinates (dim1, dim2, dim3), 1-based, integer or fractional,
%       e.g. vessels(k).pathVox or vessels(k).coordsDim123
%   voxelSizeMm: [1, 3] voxel size along dims 1, 2, 3 [mm]
%   radiusMm: [mm] either
%       - a scalar: the same radius along the whole vessel, or
%       - [m, 1]: one radius per row of pathVox (the radius at each centerline
%         voxel, e.g. radiusMap(vessel.PixelIdxList) converted to mm)
%       A voxel is in the lumen if its center is within radiusMm of a centerline
%       point, using that point's own radius (the vessel is the union of spheres
%       centered on the centerline). Keep radii at least about half a voxel
%       diagonal (e.g. max(radiusMm, 0.08) for 0.11 mm voxels), or a thin vessel
%       may capture nothing. Radii between the given points are interpolated
%   volSize: [1, 3] size of the volume, size(vol). Voxels outside it are never returned
%   arcMm: (optional) [m, 1] distance along the centerline to each point of
%       pathVox [mm]. Pass [] for the default: computed from pathVox and voxelSizeMm. Pass it if
%       pathVox is a smoothed path with its own arc length, as in extractVessels3D.m
%
% Outputs:
%   lumenIdx: [k, 1] linear indices into the volume of the lumen voxels
%       (in no particular order)
%   lumenArcMm: [k, 1] distance along the centerline [mm] of each voxel's nearest
%       centerline point (resolution 0.02 mm), measured from the first row of pathVox
%   distMm: [k, 1] distance [mm] from each voxel center to the nearest centerline point
%
% Notes:
%   - Voxels just beyond either end of the centerline (within the radius) are
%     included, with the arc position of that end.
%   - A voxel next to a junction can be returned for two vessels. Call this once
%     per vessel.
%   - A radius read from a voxelwise map is noisy from voxel to voxel. Smooth it
%     along the vessel first if a steady tube is wanted, e.g.
%     smoothdata(r, 'movmedian', 7)
%   - A voxel's position along the vessel is that of its nearest centerline
%     point, so voxels beside a sharp bend share positions.
%
% Example:
%   vox = [0.11, 0.11, 0.049]; % [mm]
%   [idx, arc] = lumenVoxels(vessels(1).pathVox, vox, 0.1, size(CBVA), vessels(1).arcMm);
%   % radius that varies along the vessel (here a taper from 0.08 to 0.2 mm)
%   r = linspace(0.08, 0.2, size(vessels(1).pathVox, 1))';
%   [idx, arc] = lumenVoxels(vessels(1).pathVox, vox, r, size(CBVA), vessels(1).arcMm);
function [lumenIdx, lumenArcMm, distMm] = lumenVoxels(pathVox, voxelSizeMm, radiusMm, volSize, arcMm)

    if nargin < 5, arcMm = []; end
    validateattributes(pathVox, {'numeric'}, {'2d', 'ncols', 3, 'nonempty', 'real', 'finite'}, mfilename, 'pathVox')
    validateattributes(voxelSizeMm, {'numeric'}, {'vector', 'numel', 3, 'positive'}, mfilename, 'voxelSizeMm')
    validateattributes(radiusMm, {'numeric'}, {'vector', 'real', 'finite', 'nonnegative'}, mfilename, 'radiusMm')
    assert(isscalar(radiusMm) || numel(radiusMm) == size(pathVox, 1), 'lumenVoxels:radiusSize', ...
        'radiusMm must be a scalar or have one value per row of pathVox (%d), but has %d.', size(pathVox, 1), numel(radiusMm))
    validateattributes(volSize, {'numeric'}, {'vector', 'nonempty', 'positive', 'integer'}, mfilename, 'volSize')
    voxelSizeMm = double(voxelSizeMm(:)).';
    volSize = double(volSize(1:3));
    pathVox = double(pathVox);
    radiusMm = double(radiusMm(:));
    if isscalar(radiusMm), radiusMm = repmat(radiusMm, size(pathVox, 1), 1); end

    if isempty(arcMm)
        arcMm = [0; cumsum(vecnorm(diff(pathVox .* voxelSizeMm, 1, 1), 2, 2))];
    end
    arcMm = double(arcMm(:));
    assert(numel(arcMm) == size(pathVox, 1), 'lumenVoxels:arcSize', 'arcMm must have one value per row of pathVox.')

    % Repeated points (zero-length steps) would break the interpolation
    keep = [true; diff(arcMm) > 0];
    pathVox = pathVox(keep, :);
    arcMm = arcMm(keep);
    radiusMm = radiusMm(keep);

    % Densify the centerline so the nearest-point search is fine enough
    if numel(arcMm) < 2
        t = arcMm;
        P = pathVox;
        rP = radiusMm;
    else
        t = linspace(arcMm(1), arcMm(end), max(2, ceil((arcMm(end) - arcMm(1)) / 0.02))).';
        P = interp1(arcMm, pathVox, t);
        rP = interp1(arcMm, radiusMm, t);
    end

    % Search box: the centerline's extent plus the radius, kept inside the volume
    pad = ceil(max(rP) ./ voxelSizeMm);
    lo = max(floor(min(P, [], 1)) - pad, 1);
    hi = min(ceil(max(P, [], 1)) + pad, volSize);
    if any(lo > hi)
        lumenIdx = zeros(0, 1); lumenArcMm = zeros(0, 1); distMm = zeros(0, 1);
        return
    end
    [g1, g2, g3] = ndgrid(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3));
    Q = [g1(:), g2(:), g3(:)];

    % For each candidate voxel: its nearest centerline point, and whether it
    % lies within the radius of any centerline point. In blocks, to limit memory
    Pm = P .* voxelSizeMm;
    Qm = Q .* voxelSizeMm;
    nQ = size(Q, 1);
    dist = zeros(nQ, 1);
    nearest = zeros(nQ, 1);
    in = false(nQ, 1);
    block = max(1, floor(4e6 / size(Pm, 1)));
    for s = 1:block:nQ
        ii = s:min(s + block - 1, nQ);
        D = sqrt((Qm(ii, 1) - Pm(:, 1).').^2 + (Qm(ii, 2) - Pm(:, 2).').^2 + (Qm(ii, 3) - Pm(:, 3).').^2); % [voxels, centerline points]
        [dist(ii), nearest(ii)] = min(D, [], 2);
        in(ii) = min(D - rP.', [], 2) <= 0;
    end

    lumenIdx = sub2ind(volSize, Q(in, 1), Q(in, 2), Q(in, 3));
    lumenArcMm = t(nearest(in));
    distMm = dist(in);
end
