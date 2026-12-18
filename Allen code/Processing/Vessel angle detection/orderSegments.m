% Description:
%   Find end points of each detected segment (using the output of
%   bwconncomp on a skeletonized vessel map) and order each segment's
%   voxels - along the path
% My modifications to what Claude wrote

% ***** TO DO ****:
%   Add an optional 'flow direction' input to order the voxels along the
%   flow direction

% Inputs:
%   voxelInds: linear indices of the voxels on a segment (e.g., CC.PixelIdxList{1})
%   vs: size of the volume [voxels]
function [voxelInds_ordered] = orderSegments(voxelInds, vs)
    [vx, vy, vz] = ind2sub(vs, voxelInds); % Get (un-ordered) vessel coords for one detected segment

    D = sqrt((vx - vx').^2 + (vy - vy').^2 + (vz - vz').^2); % Pairwise distances between voxels in the segment
    D(D > sqrt(3)) = 0; % keep 26-neighbors only - remove edges between non-neighbor nodes (sqrt(3) is the center-to-edge corner distance in voxels)
    G = graph(D, 'upper'); % Use D as the adjacency matrix - edge weights are the distances
    refNode = 1; % Choose a reference node
    dist1 = distances(G, refNode); % Get the distances (sum of edge weights) from the reference node to every other node
    dist1(isinf(dist1)) = -1;
    [~, e1] = max(dist1); % Get the node index which is farthest from the reference node: this is endpoint #1
    dist2 = distances(G, e1); % Get the distances (sum of edge weights) from the first endpoint node to every other node
    dist2(isinf(dist2)) = -1;
    [~, e2] = max(dist2); % Get endpoint #2

    voxelInds_ordered = voxelInds(shortestpath(G, e1, e2)); % Get the ordered voxels along the path from endpoint #1 to endpoint #2
    voxelInds_ordered = voxelInds_ordered(:);
    % Keep a consistent direction: start at the deeper end (larger dim 3)
    % if X(e1, 3) < X(e2, 3)
    if vz(e1) < vz(e2)
        voxelInds_ordered = flipud(voxelInds_ordered);
    end


end