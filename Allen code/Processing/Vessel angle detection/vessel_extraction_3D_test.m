%% Add the Processing folder (and subfolders) to path
codeDir = cd;
codeDir_split = split(string(codeDir), filesep);
% AllenVerasonicsCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "Allen code"))), '\') + "\Verasonics");
AllenProcessingCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "BU-Code"))), '\') + "\Allen Code\Processing\");
addpath(genpath(AllenProcessingCodePath))

%% Load params
if ~exist('PDpath', 'var')
    PDpath = uigetdir('D:\Allen\Data\', 'Select the Processed data (PDI, CDI) path');
    PDpath = [PDpath, '\'];
end

% Load acquisition parameters: params.mat
if ~exist('P', 'var')
    % Choose and load the params.mat file (from the acquisition)
    [params_filename, params_pathname, ~] = uigetfile('*.mat', 'Select the params file', [PDpath, '..\params.mat']);
    load([params_pathname, params_filename])
end

if ~exist('PData', 'var')
    % Choose and load the RFTimeTagsPerChannel.mat file (from the acquisition and running readRFTimeTags.m)
    [PData_filename, PData_pathname, ~] = uigetfile('*.mat', 'Select the PData file', [PDpath, '..\PData.mat']);
    load([PData_pathname, PData_filename])
end

load([PDpath, 'fUS_proc_params.mat'])
[x_mm, y_mm, z_mm] = getReconCoords3D(PData, P);
if ~exist('voxelRange', 'var')
    voxelRange = Mcr_voxelRange;
end
x_mm = x_mm(voxelRange{1});
y_mm = y_mm(voxelRange{2});
z_mm = z_mm(voxelRange{3});

%% Extract individual vessels
% CBVA is computed above. To run this section on its own, load it (first save it
% with: save([PDpath, 'PDIA_CBVA.mat'], 'PDIA', 'CBVA'))
% if ~exist('CBVA', 'var')
%     load([PDpath, 'PDIA_CBVA.mat'], 'PDIA', 'CBVA')
% end

map = squeeze(abs(g1_avg(:, :, :, 2)));
figure; imagesc(squeeze(max(map, [], 1)).'); colormap turbo

voxelSizeMm = abs([median(diff(x_mm)), median(diff(y_mm)), median(diff(z_mm))]); % [x, y, z] voxel size [mm]

%%
sigmas = [1:5];
spacing = voxelSizeMm ./ min(voxelSizeMm);
vTau = 1;
brightondark = true;
vesselness = vesselness3D(map, sigmas, spacing, vTau, brightondark);

figure; imagesc(squeeze(max(vesselness, [], 1))'); colormap parula; colorbar; title('Vesselness probability')

%% Vesselness threshold
vt = 0.4;
vesselnessMask = vesselness >= vt;
figure; imagesc(squeeze(max(vesselnessMask, [], 1))'); colormap parula; colorbar; title('masked vesselness')

%% Skeletonize
minBranchLength = 3; % in voxels
skel = bwskel(vesselnessMask, MinBranchLength = minBranchLength); % Skeleton logical map

figure; imagesc(squeeze(max(skel, [], 1))'); colormap parula; colorbar; title('skeleton')

%% Get branch points and a list of vessel centerlines after cutting at those branch points
bp = bwmorph3(skel, 'branchpoints'); % Branch points logical map
bep = bwmorph3(skel, 'endpoints'); % Branch end points logical map

bp_cut = skel; bp_cut(bp) = false;

cc = bwconncomp(bp_cut, 26); % Get connected components

vs = size(map); % volume size


%% Create a radius map
radiusMap = bwdist(~vesselnessMask, "euclidean");
figure; imagesc(squeeze(max(radiusMap, [], 1))'); colormap jet;
% test = radiusMap; test(~skel) = 0;

%% Get "lumen" voxels - TESTING
% TESTING
test_voxelInds = cc.PixelIdxList{11};
[voxelInds_ordered] = orderSegments(test_voxelInds, vs);
[vx, vy, vz] = ind2sub(vs, voxelInds_ordered);
% figure; scatter3(vx, vy, vz, linspace(1, 255, length(vx)))
centerCoords = [vx, vy, vz]; % matrix of the centerline coordinates
rads = radiusMap(voxelInds_ordered);
figure; scatter3(vx, vy, vz, rads.^2 .* 100)


% Create a search box of candidate voxels to include
%   Bounds of the box are the extremest values of each segment, extended by the max radius (clipped to volume extents)
extra = ceil(max(rads)); % extension size [whole voxels]
lb = max(min(centerCoords, [], 1) - extra, 1);
ub = min(max(centerCoords, [], 1) + extra, vs);
[X, Y, Z] = meshgrid(lb(1):ub(1), lb(2):ub(2), lb(3):ub(3));
X = X(:); Y = Y(:); Z = Z(:);
gridMask = false([length(X), 1]);
for j = 1:length(voxelInds_ordered)
    gridMask = gridMask | ( (X - vx(j)).^2 + (Y - vy(j)).^2 + (Z - vz(j)).^2 <= rads(j)^2 );
end
lumenCoords = [X(gridMask), Y(gridMask), Z(gridMask)];
figure; scatter3(vx, vy, vz, rads.^2 .* 100, 'filled'); hold on; scatter3(lumenCoords(:, 1), lumenCoords(:, 2), lumenCoords(:, 3), 100); hold off
lumenIdx = sub2ind(vs, lumenCoords);

[lumenIdx, lumenArcMm, distMm] = lumenVoxels([vx, vy, vz], voxelSizeMm, max(voxelSizeMm) * sqrt(2)/2, vs);
% [lx, ly, lz] = ind2sub(vs, lumenIdx);
% figure; scatter3(lx, ly, lz, 100)

%% Create a 'vessels' struct to store all the information
minRad = max(voxelSizeMm) * sqrt(2)/2; % [mm]

% warning("I want to create my own lumen = spheres along the centerline code")
warning("Likely need to calculate radiusMap from an isotropic map")

vessels = struct();
numSegments = numel(cc.PixelIdxList);
for j = 1:numSegments % Go through each segment and add its info to a struct
    [voxelInds_ordered] = orderSegments(cc.PixelIdxList{j}, vs);
    [vx, vy, vz] = ind2sub(vs, voxelInds_ordered);

    vessels(j).PixelIdxList = voxelInds_ordered;
    vessels(j).coordsDim123 = [vx, vy, vz];
    vessels(j).lengthPix = numel(voxelInds_ordered);

    % [lumenIdx, lumenArcMm, distMm] = lumenVoxels([vx, vy, vz], voxelSizeMm, movmean(radiusMap(voxelInds_ordered) .* max(voxelSizeMm), 3), vs);
    
    [lumenCoords, lumenIdx] = getLumenCoords(voxelInds_ordered, vs, radiusMap(voxelInds_ordered) - 1 + sqrt(2)); % The -1 assumes radiusMap is discretized with a minimum vessel radius of 1. + sqrt(2) is to allow for along-axis corner connectivity.

    vessels(j).lumenIdx = lumenIdx;
    % vessels(j).direction = meanDir;
    % vessels(j).azimuthDeg = atan2d(meanDir(2), meanDir(1));
    % vessels(j).elevationDeg = asind(max(min(meanDir(3), 1), -1));
    % vessels(j).straightness = D(1) - D(2);
    vessels(j).meanVesselness = double(mean(vesselness(voxelInds_ordered)));
    % vessels(j).pathVox = pathVox;
end

%%
vesselBrowserGUI(vessels, map)

%% test to see if my getLumenCoords code is robust enough to get the whole vessel
lumenMapTest = zeros(vs);
for j = 1:numSegments
    lumenMapTest(vessels(j).lumenIdx) = 1;
end
figure; imagesc(squeeze(max(lumenMapTest, [], 1))');
% volumeViewer(lumenMapTest)

%% Vesselness filter
% Parameters tuned on the 11-20-2026 AZ07 dataset (see extractVessels3D.m).
% 'Threshold' is the main knob: 0.6 finds more vessels, with more false positives.
% (Previous call: vesselAngle3D(CBVA, 1:0.5:5, [1 1 1], 0.5, true, 0.01, 1, 3))
[vessels, ves_info] = extractVessels3D(map, voxelSizeMm, 'LocalNormMm', 1.15, 'Gamma', 1, ...
    'SigmasMm', 0.075:0.025:0.2, 'Tau', 0.75, 'Threshold', 0.5, ...
    'MinBranchMm', 0.4, 'MinLengthMm', 0.4, 'MinContrast', 1.2);
vesselness = ves_info.vesselness;
vesselMask = ves_info.vesselMask;
fprintf('%d vessels detected\n', numel(vessels))

figure; imagesc(squeeze(max(vesselness, [], 1))'); colormap parula; colorbar; title('Vesselness probability')

% Browse the vessels in 3D
vesselBrowserGUI(vessels, map, 'Coords', {x_mm, y_mm, z_mm})
