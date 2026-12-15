%% Same as calc_g1_avg_LE.m, but the first block is no longer loaded twice (saves about 26 s per run from the USB drive), and
% the blocks can be loaded in parallel (see sumG1Files.m and numWorkers below). Saves the same g1_avg.mat

%% Choose processed data directory, params
if ~exist('PDpath', 'var')
    PDpath = uigetdir('D:\Allen\Data\', 'Select the Processed data path');
    PDpath = [PDpath, '\'];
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

% Prompt for parameter user input
if ~exist('numBlocks', 'var')
    filesToFitPrompt = {'Start block', 'End block'};
    filesToFitDefaults = {'1', ''};
    filesToFitUserInput = inputdlg(filesToFitPrompt, 'Input Parameters', 1, filesToFitDefaults);
    startBlock = str2double(filesToFitUserInput{1});
    endBlock = str2double(filesToFitUserInput{2});
    clearvars filesToFitPrompt filesToFitDefaults filesToFitUserInput
    numBlocks = endBlock - startBlock + 1;
end

% blocksToUse = 1:numBlocks;
blocksToUse = startBlock:endBlock;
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
end

%% Sum g1 over all the slices of all the blocks
numWorkers = 1; % One block at a time. From the USB hard drive this is fastest: the drive is the limit (about 26 s per block)
% numWorkers = 4; % Blocks loaded in parallel: about 1.5x faster, but only if the blocks are on an SSD or already in memory. Each worker needs about 7 GB of memory for a block with 10 slices of 60 frames

% Block dimensions from the first file's header, without reading its data
m = matfile([PDpath, blockFilenames{1}]);
sz = size(m, 'g1');
sliceDim = length(sz); % Slice dimension should be the last
slicesPerBlock = sz(sliceDim); % Number of slices per block
fDim = length(sz) - 1; % Frame dimension should be the second to last

tic
g1_sum = sumG1Files(fullfile(PDpath, blockFilenames), sliceDim, numWorkers);
toc

g1_avg = g1_sum ./ (slicesPerBlock*length(blocksToUse));
% voxelTimeseriesGUI(g1_avg, abs(g1_avg(:, :, :, 2)), 'Colormap', 'turbo', 'ComplexMode', 'abs')

save([PDpath, 'g1_avg.mat'], 'g1_avg', '-v7.3')
