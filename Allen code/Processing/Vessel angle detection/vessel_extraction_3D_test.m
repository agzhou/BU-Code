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
