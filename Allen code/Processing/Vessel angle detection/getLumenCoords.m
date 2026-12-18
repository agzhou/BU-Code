% Description:
%   Find the "lumen voxels" of each detected vessel segment (using the output of
%   bwconncomp on a skeletonized vessel map - starting from the skeleton/centerline)


% Inputs:
%   voxelInds: linear indices of the voxels on a segment (e.g., CC.PixelIdxList{1})
%   vs: size of the volume [voxels]
%   rads: vessel radius at each point along the centerline [voxels]

% Outputs:
%   lumenCoords: [# voxels, 3] coordinates (x, y, z) of lumen voxels in that vessel segment
%   lumenIdx: linear indices corresponding to lumenCoords and volume size vs

function [lumenCoords, lumenIdx] = getLumenCoords(voxelInds, vs, rads)

    [vx, vy, vz] = ind2sub(vs, voxelInds);
    % figure; scatter3(vx, vy, vz, linspace(1, 255, length(vx)))
    centerCoords = [vx, vy, vz]; % matrix of the centerline coordinates
    % rads = radiusMap(voxelInds_ordered);
    % figure; scatter3(vx, vy, vz, rads.^2 .* 100)
    
    % Create a search box of candidate voxels to include
    %   Bounds of the box are the extremest values of each segment, extended by the max radius (clipped to volume extents)
    extra = ceil(max(rads)); % extension size [whole voxels]
    lb = max(min(centerCoords, [], 1) - extra, 1);
    ub = min(max(centerCoords, [], 1) + extra, vs);
    [X, Y, Z] = meshgrid(lb(1):ub(1), lb(2):ub(2), lb(3):ub(3));
    X = X(:); Y = Y(:); Z = Z(:);
    gridMask = false([length(X), 1]);
    for j = 1:length(voxelInds)
        gridMask = gridMask | ( (X - vx(j)).^2 + (Y - vy(j)).^2 + (Z - vz(j)).^2 <= rads(j)^2 ); % OR all the coordinates that lie within radius rads(j) of each centerline voxel j
    end
    lumenCoords = [X(gridMask), Y(gridMask), Z(gridMask)]; % Store the actual coordinates
    % figure; scatter3(vx, vy, vz, rads.^2 .* 100, 'filled'); hold on; scatter3(lumenCoords(:, 1), lumenCoords(:, 2), lumenCoords(:, 3), 100); hold off
    lumenIdx = sub2ind(vs, lumenCoords(:, 1), lumenCoords(:, 2), lumenCoords(:, 3)); % Store linear indices
end