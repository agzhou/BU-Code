% Description: Extract individual vessel segments from a 3D structural fUS
% volume with anisotropic voxels. Wrapper around vesselnessAngle3D.m with the
% pre- and post-processing that the raw filter needs on RCA data:
%
%   1. Local intensity normalization, I ./ (local mean + median), capped at 2.
%      The Jerman filter scales its response by the strongest ridge in the
%      whole volume, so without this a very bright vessel (e.g. the superior
%      sagittal sinus) suppresses the detection of the other vessels
%   2. Resampling to isotropic voxels. vesselnessAngle3D takes finite
%      differences per voxel, so its Hessian (and vessel directions) is only
%      correct when the voxels are cubes
%   3. Vesselness filter -> brain mask -> threshold -> skeleton -> cut at
%      branch points
%   4. Each segment is ordered end to end, and mapped back onto the ORIGINAL
%      voxel grid, so the indices can be used directly on CBVi / scalogram data
%
% Inputs:
%   I: [n1, n2, n3] structural volume (e.g. CBVA), vessels bright
%   voxelSizeMm: [1, 3] voxel size along dims 1, 2, 3 [mm]
%       (e.g. [median(diff(x_mm)), median(diff(y_mm)), median(diff(z_mm))])
%
% Name/Value parameters (the filter defaults were tuned on the 11-20-2026
% AZ07 awake resting CBVA, voxels 0.11 x 0.11 x 0.049 mm):
%   'LocalNormMm'  side of the box for the local mean [mm]; 0 = no normalization
%   'Gamma'        intensity compression exponent, applied after normalization
%   'SigmasMm'     Gaussian scales of the filter [mm]
%   'Tau'          Jerman response uniformity, 0.5-1 (lower = stronger response)
%   'Threshold'    threshold on the [0, 1] vesselness
%   'MinBranchMm'  skeleton spurs shorter than this are pruned [mm]
%   'MinLengthMm'  segments shorter than this are discarded [mm]
%   'MinContrast'  segments with centerline / local mean intensity below this
%                  are discarded
%   'Mask'         logical [n1, n2, n3] search region. [] = automatic: smoothed
%                  I > MaskFraction * median, largest connected piece
%   'MaskFraction' see 'Mask'
%
% Outputs:
%   vessels: 1 x N struct array, longest first. Same fields as vesselAngle3D
%     (PixelIdxList, coordsDim123, lengthPix, direction, azimuthDeg,
%     elevationDeg, straightness, meanVesselness), with the voxel indices on
%     the original grid and ORDERED from one end of the vessel to the other,
%     and the direction in physical (not voxel) space. Additional fields:
%       .pathVox    [m, 3] smooth centerline, fractional (dim1, dim2, dim3)
%                   indices on the original grid
%       .arcMm      [m, 1] distance along the centerline of each point [mm]
%       .lengthMm   total centerline length [mm]
%       .radiusMm   apparent radius (from the thresholded vesselness) [mm]
%       .contrast   centerline intensity / local mean intensity
%       .lumenIdx   linear indices of the original-grid voxels in the vessel
%       .lumenArcMm position of each lumen voxel along the centerline [mm]
%   info: struct with vesselness, vesselMask, brainMask (original grid) and
%     the parameters used
%
% Requires vesselnessAngle3D.m (and eig3volume mex) and Image Processing Toolbox
%
% Example:
%   vessels = extractVessels3D(CBVA, [0.11, 0.11, 0.0493]);
%   vesselBrowserGUI(vessels, CBVA)
function [vessels, info] = extractVessels3D(I, voxelSizeMm, varargin)

    p = inputParser;
    addParameter(p, 'LocalNormMm', 1.15);
    addParameter(p, 'Gamma', 1);
    addParameter(p, 'SigmasMm', 0.075:0.025:0.2);
    addParameter(p, 'Tau', 0.75);
    addParameter(p, 'Threshold', 0.7);
    addParameter(p, 'MinBranchMm', 0.4);
    addParameter(p, 'MinLengthMm', 0.4);
    addParameter(p, 'MinContrast', 1.2);
    addParameter(p, 'Mask', []);
    addParameter(p, 'MaskFraction', 0.45);
    parse(p, varargin{:});
    prm = p.Results;

    I = single(I);
    I(~isfinite(I)) = 0;
    I = max(I, 0);
    n = size(I);
    voxelSizeMm = abs(voxelSizeMm(:)).';
    d = min(voxelSizeMm); % isotropic voxel size [mm]

    % Isotropic grid, as fractional indices into the original grid
    G = cell(1, 3);
    for k = 1:3
        G{k} = 1 : d/voxelSizeMm(k) : n(k);
    end
    ni = cellfun(@numel, G);

    % ===== 1. Brain mask ===== %
    brainMask = prm.Mask;
    if isempty(brainMask)
        S = imgaussfilt3(I, 0.33 ./ voxelSizeMm);
        brainMask = keepLargest(S > prm.MaskFraction * median(S(:)));
    end
    maskIso = resampleVol(single(brainMask), G) > 0.5;

    % ===== 2. Vesselness on the normalized, isotropic volume ===== %
    J = I;
    if prm.LocalNormMm > 0
        box = 2 * max(round((prm.LocalNormMm ./ voxelSizeMm - 1) / 2), 1) + 1; % odd size [voxels]
        J = min(I ./ max(imboxfilt3(I, box) + median(I(:)), eps('single')), 2);
    end
    J = resampleVol(J .^ prm.Gamma, G);
    [~, vesselnessIso, dir1, dir2, dir3] = evalc('vesselnessAngle3D(J, prm.SigmasMm ./ d, [1; 1; 1], prm.Tau, true)'); % evalc silences the per-sigma printout
    clear J
    vesselnessIso(~maskIso) = 0;

    % ===== 3. Threshold, skeletonize, cut at branch points ===== %
    maskVes = vesselnessIso > prm.Threshold;
    skel = bwskel(maskVes, 'MinBranchLength', round(prm.MinBranchMm / d));
    nbrCount = convn(single(skel), ones(3, 3, 3, 'single'), 'same') - single(skel);
    segSkel = skel & ~imdilate(skel & (nbrCount >= 3), ones(3, 3, 3));
    CC = bwconncomp(segSkel, 26);

    radiusMap = bwdist(~maskVes) * d;
    Iiso = resampleVol(I, G);
    boxSize = 2*round(0.3/d) + 1; % ~0.6 mm neighborhood for the local background
    localMean = imboxfilt3(Iiso, boxSize);

    % ===== 4. Per-segment measurements, mapped back to the original grid ===== %
    vessels = emptyVessels();
    for k = 1:CC.NumObjects
        idx = orderPath(CC.PixelIdxList{k}, ni);
        if numel(idx) < 3
            continue
        end
        [s1, s2, s3] = ind2sub(ni, idx);
        pathIso = [s1, s2, s3];
        pathIso = smoothdata(pathIso, 1, 'movmean', 5, 'SamplePoints', (1:numel(idx))');
        pathMm = (pathIso - 1) * d;
        arcMm = [0; cumsum(vecnorm(diff(pathMm, 1, 1), 2, 2))];
        lengthMm = arcMm(end);
        contrast = double(median(Iiso(idx)) / max(median(localMean(idx)), eps('single')));
        if lengthMm < prm.MinLengthMm || contrast < prm.MinContrast
            continue
        end

        v = double([dir1(idx), dir2(idx), dir3(idx)]);
        w = double(vesselnessIso(idx));
        ok = all(isfinite(v), 2);
        v = v(ok, :); w = w(ok);
        if isempty(w) || sum(w) == 0
            continue
        end
        w = w / sum(w);
        [V, D] = eig((v .* w)' * v, 'vector'); % Sign-invariant orientation tensor, as in vesselAngle3D.m
        [D, order] = sort(D, 'descend');
        meanDir = V(:, order(1))';
        [~, signIdx] = max(abs(meanDir));
        meanDir = meanDir * sign(meanDir(signIdx));

        radiusMm = double(median(radiusMap(idx)));

        % Original-grid coordinates
        pathVox = zeros(size(pathIso));
        for q = 1:3
            pathVox(:, q) = (pathIso(:, q) - 1) * d / voxelSizeMm(q) + 1;
        end
        c = min(max(round(pathVox), 1), n);
        pix = sub2ind(n, c(:, 1), c(:, 2), c(:, 3));
        [pix, first] = unique(pix, 'stable');

        [lumenIdx, lumenArcMm] = lumenVoxels(pathVox, arcMm, voxelSizeMm, max(radiusMm, 0.08), n);

        e = numel(vessels) + 1;
        vessels(e).PixelIdxList = pix;
        vessels(e).coordsDim123 = c(first, :);
        vessels(e).lengthPix = numel(pix);
        vessels(e).direction = meanDir;
        vessels(e).azimuthDeg = atan2d(meanDir(2), meanDir(1));
        vessels(e).elevationDeg = asind(max(min(meanDir(3), 1), -1));
        vessels(e).straightness = D(1) - D(2);
        vessels(e).meanVesselness = double(mean(vesselnessIso(idx)));
        vessels(e).pathVox = pathVox;
        vessels(e).arcMm = arcMm;
        vessels(e).lengthMm = lengthMm;
        vessels(e).radiusMm = radiusMm;
        vessels(e).contrast = contrast;
        vessels(e).lumenIdx = lumenIdx;
        vessels(e).lumenArcMm = lumenArcMm;
    end

    if ~isempty(vessels)
        [~, order] = sort([vessels.lengthMm], 'descend');
        vessels = vessels(order);
    end

    if nargout > 1
        % Sample the isotropic results back at the original voxel centers
        Q = cell(1, 3);
        for k = 1:3
            Q{k} = min((0:n(k)-1) * voxelSizeMm(k) / d + 1, ni(k));
        end
        info.vesselness = resampleVol(vesselnessIso, Q);
        info.vesselMask = info.vesselness > prm.Threshold;
        info.brainMask = brainMask;
        info.voxelSizeMm = voxelSizeMm;
        info.isoVoxelMm = d;
        info.params = rmfield(prm, 'Mask');
    end
end

% ------------------------------------------------------------------------- %
function J = resampleVol(V, G)
    F = griddedInterpolant(V, 'linear');
    J = F(G);
end

function mask = keepLargest(mask)
    CC = bwconncomp(mask, 26);
    if CC.NumObjects > 1
        [~, big] = max(cellfun(@numel, CC.PixelIdxList));
        mask = false(size(mask));
        mask(CC.PixelIdxList{big}) = true;
    end
end

% Order the voxels of one skeleton piece from end to end: the longest of the
% shortest paths through its 26-neighbor graph
function path = orderPath(idx, sz)
    if numel(idx) < 3
        path = idx;
        return
    end
    [a, b, c] = ind2sub(sz, idx);
    X = [a, b, c];
    D = sqrt((a - a').^2 + (b - b').^2 + (c - c').^2);
    D(D > 1.8) = 0; % keep 26-neighbors only
    G = graph(D, 'upper');
    dist = distances(G, 1);
    dist(isinf(dist)) = -1;
    [~, e1] = max(dist);
    dist = distances(G, e1);
    dist(isinf(dist)) = -1;
    [~, e2] = max(dist);
    path = idx(shortestpath(G, e1, e2));
    path = path(:);
    % Keep a consistent direction: start at the deeper end (larger dim 3)
    if X(e1, 3) < X(e2, 3)
        path = flipud(path);
    end
end

% Original-grid voxels within radius of the centerline, and where along it
function [lumenIdx, lumenArcMm] = lumenVoxels(pathVox, arcMm, voxelSizeMm, radiusMm, n)
    % Densify the centerline so the nearest-point search is fine enough
    t = linspace(0, arcMm(end), max(2, ceil(arcMm(end)/0.02))).';
    P = interp1(arcMm, pathVox, t);
    pad = ceil(radiusMm ./ voxelSizeMm);
    lo = max(floor(min(P, [], 1)) - pad, 1);
    hi = min(ceil(max(P, [], 1)) + pad, n);
    [g1, g2, g3] = ndgrid(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3));
    Q = [g1(:), g2(:), g3(:)];
    [dist, nearest] = pdist2(P .* voxelSizeMm, Q .* voxelSizeMm, 'euclidean', 'Smallest', 1);
    in = dist(:) <= radiusMm;
    lumenIdx = sub2ind(n, Q(in, 1), Q(in, 2), Q(in, 3));
    lumenArcMm = t(nearest(in));
end

function s = emptyVessels()
    f = {'PixelIdxList', 'coordsDim123', 'lengthPix', 'direction', 'azimuthDeg', 'elevationDeg', ...
         'straightness', 'meanVesselness', 'pathVox', 'arcMm', 'lengthMm', 'radiusMm', 'contrast', ...
         'lumenIdx', 'lumenArcMm'};
    args = [f; repmat({{}}, 1, numel(f))];
    s = struct(args{:});
end
