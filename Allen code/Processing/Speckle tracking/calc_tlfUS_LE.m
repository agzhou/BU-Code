%% Choose processed data directory, params
if ~exist('PDpath', 'var')
    PDpath = uigetdir('D:\Allen\Data\', 'Select the Processed data path');
    PDpath = [PDpath, '\'];
end

if ~exist('svpath', 'var')
    svpath = uigetdir(PDpath, 'Select the save path');
    svpath = [svpath, '\'];
end

% Load processing parameters: fUS_proc_params.mat
load([PDpath, 'fUS_proc_params.mat'])

% Load acquisition parameters: params.mat
if ~exist('P', 'var')
    % Choose and load the params.mat file (from the acquisition)
    [params_filename, params_pathname, ~] = uigetfile('*.mat', 'Select the params file', [PDpath, '..\params.mat']);
    load([params_pathname, params_filename])
end

%% Define blocks to use
blocksToUse = 1:numBlocks;
blockFilenames = {};
if isfield(P, 'fsFileName') % If FastSave was used, indices start from 0
    fileOffset = 0;
else
    fileOffset = 1;
end
for bi = 1:length(blocksToUse)
    blockNum = blocksToUse(bi);

    blockStartFile = (blockNum-1)*blockSize + fileOffset;
    blockEndFile = blockStartFile + blockSize - 1;
    blockFilenames{bi} = sprintf('fUSdata-block-%d-%d.mat', blockStartFile, blockEndFile);
    blockSaveFilenames{bi} = sprintf('tlfUSdata-block-%d-%d.mat', blockStartFile, blockEndFile);
end

%%
% load([PDpath, blockFilenames{1}], 'g1') % load first file
% % voxelTimeseriesGUI(squeeze(g1(:, :, :, :, 2)), abs(g1(:, :, :, 2, 2)), 'Colormap', 'turbo', 'ComplexMode', 'abs')
% 
% sliceDim = length(size(g1)); % Slice dimension should be the last
% slicesPerBlock = size(g1, sliceDim); % Number of slices per block
% fDim = length(size(g1)) - 1; % Frame dimension should be the second to last

% Define functions for calculating tl-fUS parameters
CBFS = @(tau_2, tau_1, g1_tau_2, g1_tau_1) squeeze( 1./(sqrt(tau_2 ^2 - tau_1 ^2) * 1) .* sqrt(abs(log(abs(g1_tau_1) ./ abs(g1_tau_2)))) );
% CBF = @(tau_2, tau_1, g1_tau_2, g1_tau_1) 1./sqrt(tau_2 ^2 - tau_1 ^2) .* sqrt(abs(abs(g1_tau_1) ./ abs(g1_tau_2)));
CBV = @(tau_1, g1_tau_1) abs(squeeze(g1_tau_1)) ./ (1 - abs(squeeze(g1_tau_1)));

% Temporarily hard code which time lags to use for tl-fUS
tau1_index_CBF = 2;
tau2_index_CBF = 5;
tau1_index_CBV = 2;

% % Initialize g1 sum variable
% temp = size(g1);
% g1_sum = zeros(temp(1:fDim));
for bi = 1:length(blocksToUse)
% for bi = 1

    disp("Loading block " + num2str(blocksToUse(bi)))
    load([PDpath, blockFilenames{bi}], 'g1')
    
    CBFSi = CBFS(tau(tau2_index_CBF), tau(tau1_index_CBF), g1(:, :, :, tau2_index_CBF, :), g1(:, :, :, tau1_index_CBF, :));
    CBVi = CBV(tau(tau1_index_CBV), g1(:, :, :, tau1_index_CBV, :));

    save([svpath, blockSaveFilenames{bi}], 'CBVi', 'CBFSi')
end

% for j = 1:size(CBVi, 4)
%     figure; imagesc(squeeze(max(CBVi(:, :, :, j), [], 1)).'); colormap turbo; colorbar
% end
% voxelTimeseriesGUI(g1_avg, abs(g1_avg(:, :, :, 2)), 'Colormap', 'turbo', 'ComplexMode', 'abs')