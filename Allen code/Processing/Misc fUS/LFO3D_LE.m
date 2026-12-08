%% Description: Look for low frequency oscillations in 3D fUS data
% (long ensemble version)

%% Add the Processing folder (and subfolders) to path
codeDir = cd;
codeDir_split = split(string(codeDir), filesep);
% AllenVerasonicsCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "Allen code"))), '\') + "\Verasonics");
AllenProcessingCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "BU-Code"))), '\') + "\Allen Code\Processing\");
addpath(genpath(AllenProcessingCodePath))

%% Choose processed data directory, params, and RF timetags data file
if ~exist('PDpath', 'var')
    PDpath = uigetdir('D:\Allen\Data\', 'Select the Processed data (PDI, CDI) path');
    PDpath = [PDpath, '\'];
end

if ~exist('tlfUSpath', 'var')
    tlfUSpath = uigetdir(PDpath, 'Select the tl-fUS data path');
    tlfUSpath = [tlfUSpath, '\'];
end

% if ~exist('FRpath', 'var')
%     FRpath = uigetdir(PDpath, 'Select the vUS fit results data path');
%     FRpath = [FRpath, '\'];
% end

% Load acquisition parameters: params.mat
if ~exist('P', 'var')
    % Choose and load the params.mat file (from the acquisition)
    [params_filename, params_pathname, ~] = uigetfile('*.mat', 'Select the params file', [PDpath, '..\params.mat']);
    load([params_pathname, params_filename])
end

% Load RF time tags: RFtimeTags.mat
if ~exist('RFtimeTags', 'var')
    % Choose and load the RFTimeTagsPerChannel.mat file (from the acquisition and running readRFTimeTags.m)
    [RFTT_filename, RFTT_pathname, ~] = uigetfile('*.mat', 'Select the RF timetags file', [PDpath, '..\RFTimeTagsPerChannel.mat']);
    load([RFTT_pathname, RFTT_filename])
end

% % Load trigger (stimulus) data: triggerData.mat
% % if ~exist('inScanData', 'var')
%     % Choose and load the RFTimeTagsPerChannel.mat file (from the acquisition and running readRFTimeTags.m)
%     [triggerData_filename, triggerData_pathname, ~] = uigetfile('*.mat', 'Select the trigger data file', [PDpath, '..\triggerData.mat']);
%     load([triggerData_pathname, triggerData_filename])
% % end

clearvars params_filename params_pathname triggerData_filename triggerData_pathname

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

%% Adjust RF timetags
% Create RF timetag-per-superframe vector and subtract so it starts at 0.
%   RFtimeTags is a (# frames per superframe, # channels, # superframes matrix of RF time tags, in seconds, of the start of each frame's acquisition.
RFTT_start = min(RFtimeTags, [], 'all'); % Get the first timetag value to subtract from the rest, so it starts from 0
channelDim = 2;
RFTT = squeeze(mean(RFtimeTags - RFTT_start, channelDim)); % Also collapse the channel dimension, since time tags should be the same across channels
sfStarts = RFTT(1, :).'; % Superframe start times [s]

% Visualize stim and superframe times
figure
% plot(stimTimestamps, stim)
maxValue = 1; % max value of the stim, for shading
minValue = 0;
yshade = [maxValue, minValue, minValue, maxValue]; % Go top right and clockwise for the shading patch vertices
frameRate = checkFrameRate(P, [RFTT_pathname]);
sfWidth = P.numFramesPerBuffer/frameRate; % Duration of a superframe [s]
hold on
for sftt = sfStarts.'
    xshade = [sftt + sfWidth, sftt + sfWidth, sftt, sftt];
    patch(xshade, yshade, 'g', 'FaceAlpha', .3) % Plot the shaded region
end
clearvars xshade yshade maxValue minValue

% Get superframe center timestamps
sfCenters = sfStarts + sfWidth / 2;
% nsf = length(sfCenters); % # of superframes

vs = [length(voxelRange{1}), length(voxelRange{2}), length(voxelRange{3})]; % Volume size [voxels]
num_voxels = prod(vs);
% Define blocks to use
warning('need to find some way to record the # of blocks used')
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
    blockFilenames_fUSdata{bi} = sprintf('fUSdata-block-%d-%d.mat', blockStartFile, blockEndFile);
    blockFilenames_tlfUSdata{bi} = sprintf('tlfUSdata-block-%d-%d.mat', blockStartFile, blockEndFile);
end

% Times of the re-sliced chunks. The chunks can overlap, so they are read from the block files
RFTimeTags_allSFStacked_avg = mean(RFTimeTags_allSFStacked, 1);
chunkStarts = getSliceTiming_LE(PDpath, blockFilenames_fUSdata, P, RFTimeTags_allSFStacked_avg - RFTT_start); % [s]
chunkCenters = chunkStarts + sliceLen / frameRate / 2; % [s]
% FOR NOW: assume the chunk rate is constant
chunkRate = 1/median(diff(chunkStarts)); % Re-sliced chunk rate [Hz]
numChunks = numel(chunkStarts); % Number of re-sliced chunks
nUneven = nnz(abs(diff(chunkStarts) - 1/chunkRate) > 0.5/chunkRate);
if nUneven > 0
    warning('%d of the intervals between chunks differ from the median by more than half. Code currently assumes a constant chunk rate', nUneven)
end

%% Create a struct for all the relevant timing parameters and save
TD = createStruct(RFTT, sfStarts); % Processing Parameters ======> adjust as needed

if ~exist('TDsavepath', 'var')
    TDsavepath = uigetdir([PDpath, '..\'], 'Select the path to save the timing data in');
    TDsavepath = [TDsavepath, '\'];
end
save([TDsavepath, 'TD.mat'], 'TD')

%% Calculate vUS (g1 fits) for each pre-computed g1 file
% See main_vUS_3D.m

%% Go through pre-computed data files (for all superframes in the experiment) and store
% (NON-CELL VERSION)
fDim = 4;

PDIT = [];
CBVT = [];
for bi = 1:length(blocksToUse)

    disp("Loading block " + num2str(blocksToUse(bi)))
    % load([PDpath, blockFilenames_fUSdata{bi}], 'PDI')
    load([PDpath, blockFilenames_fUSdata{bi}], 'PDI', 'CBVi')
    % load([tlfUSpath, blockFilenames_tlfUSdata{bi}], 'CBVi')

    PDIT = cat(fDim, PDIT, PDI);
    CBVT = cat(fDim, CBVT, squeeze(CBVi));
    % CDIallSF{j} = cat(fDim, CDIallSF{j}, CDI{j});
end
% Average PDI and CDI across chunks
PDIA = mean(PDIT, fDim);
    % CDIA{j} = mean(CDIallSF{j}, fDim);

% Average CBVi across superframes
CBVA = mean(CBVT, fDim);

% save([PDpath, 'PDIA_CDIA.mat'], "PDIA", "CDIA")
% voxelTimeseriesGUI(PDIT, PDIA.^0.5, 'Colormap', 'turbo')
PDIT_zm = PDIT - mean(PDIT, fDim);
CBVT_zm = CBVT - mean(CBVT, fDim);
voxelTimeseriesGUI({PDIT_zm ./ max(PDIT_zm, [], fDim), CBVT_zm ./ max(CBVT_zm, [], fDim)}, CBVA, 'Colormap', 'turbo') % Compare PDI and CBV index timecourses
clearvars PDIT_zm CBVT_zm

% % Load v from vUS fits
% VallSF_SG = [];
% VallSF_RCA = [];
% CallSF_C = [];
% for fi = filenumsToUse
% 
%     disp(fi)
%     load([FRpath, 'fit_results-', num2str(fi)], 'fit_SG', 'fit_RCA', 'fit_C')
% 
%     VallSF_SG = cat(fDim, VallSF_SG, fit_SG.v);
%     VallSF_RCA = cat(fDim, VallSF_RCA, fit_RCA.v);
%     CallSF_C = cat(fDim, CallSF_C, fit_C.C);
% 
% end
% 
% voxelTimeseriesGUI(VallSF_RCA, mean(VallSF_RCA, fDim), 'Colormap', 'turbo')
% 
% % Load proxies from tl-fUS fits
% CBVT = [];
% % CBFSiallSF = cell(3, 1);
% for fi = filenumsToUse
% 
%     disp(fi)
%     load([PDpath, 'tlfUSdata-', num2str(fi)], 'CBVi', 'CBFSi')
% 
%     CBVT = cat(fDim, CBVT, CBVi);
%     % CBFSiallSF{j} = cat(fDim, CBFSiallSF{j}, CBFSi{j});
% end
% voxelTimeseriesGUI({(PDIT - mean(PDIT, fDim)) ./ max(PDIT - mean(PDIT, fDim), [], fDim), CBVT}, PDIA.^0.5, 'Colormap', 'turbo')


% %% Go through pre-computed data files (for all superframes in the experiment) and store
% % (CELL VERSION)
% fDim = 4;
% % For now, go through only PDI and CDI
% % trialsToUse = [1:10];
% % for trialInd = trialsToUse
% % 
% % end
% PDIT = cell(3, 1);
% % CDIallSF = cell(3, 1);
% for fi = filenumsToUse
% 
%     disp(fi)
%     load([PDpath, 'fUSdata-', num2str(fi)], 'PDI', 'CDI')
%     for j = 1:3
%         PDIT{j} = cat(fDim, PDIT{j}, PDI{j});
%         % CDIallSF{j} = cat(fDim, CDIallSF{j}, CDI{j});
%     end
% end
% % Average PDI and CDI across superframes
% PDIA = cell(3, 1);
% % CDIA = cell(3, 1);
% for j = 1:3
%     PDIA{j} = mean(PDIT{j}, fDim);
%     % CDIA{j} = mean(CDIallSF{j}, fDim);
% end
% % save([PDpath, 'PDIA_CDIA.mat'], "PDIA", "CDIA")
% voxelTimeseriesGUI(PDIT{3}, PDIA{3}.^0.5, 'Colormap', 'turbo')
% 
% % Load v from vUS fits
% VallSF_SG = cell(3, 1);
% VallSF_RCA = cell(3, 1);
% CallSF_C = cell(3, 1);
% for fi = filenumsToUse
% 
%     disp(fi)
%     load([FRpath, 'fit_results-', num2str(fi)], 'fit_SG', 'fit_RCA', 'fit_C')
%     % for j = 1:3
%     for j = 3
%         VallSF_SG{j} = cat(fDim, VallSF_SG{j}, fit_SG.v);
%         VallSF_RCA{j} = cat(fDim, VallSF_RCA{j}, fit_RCA.v);
%         CallSF_C{j} = cat(fDim, CallSF_C{j}, fit_C.C);
%     end
% end
% 
% voxelTimeseriesGUI(VallSF_RCA{3}, mean(VallSF_RCA{3}, fDim), 'Colormap', 'turbo')
% 
% % Load proxies from tl-fUS fits
% CBVT = cell(3, 1);
% % CBFSiallSF = cell(3, 1);
% for fi = filenumsToUse
% 
%     disp(fi)
%     load([PDpath, 'tlfUSdata-', num2str(fi)], 'CBVi', 'CBFSi')
%     for j = 1:3
%         CBVT{j} = cat(fDim, CBVT{j}, CBVi{j});
%         % CBFSiallSF{j} = cat(fDim, CBFSiallSF{j}, CBFSi{j});
%     end
% end
% voxelTimeseriesGUI({(PDIT{3} - mean(PDIT{3}, fDim)) ./ max(PDIT{3} - mean(PDIT{3}, fDim), [], fDim), CBVT{3}}, PDIA{3}.^0.5, 'Colormap', 'turbo')
% 
% % Average CBVi across superframes
% CBVA = cell(3, 1);
% % CDIA = cell(3, 1);
% for j = 1:3
%     CBVA{j} = mean(CBVT{j}, fDim);
% end

%% Smoothing test
% PDIallSF_orig = PDIT;
% % gk = [2, 2, 4]; % 3D Gaussian smoothing kernel
% gk = [1, 1, 2];
% for sfi = 1:size(PDIT{3}, fDim)
%     PDIT{3}(:, :, :, sfi) = imgaussfilt3(PDIallSF_orig{3}(:, :, :, sfi), gk);
% 
% end

%% Resample the data onto a uniform time grid, so we can FFT
% rr = 10; % Resampling rate [Hz]
% 
% % PDIallSF(isnan(PDIallSF)) = eps;
% PDIrs = permute(interp1(sfCenters(1:size(PDIallSF{3}, 4)), permute(PDIallSF{3}, [4, 1, 2, 3]), stimTimestamps(1):1/rr:stimTimestamps(end), "linear", "extrap"), [2, 3, 4, 1]);
% % CDIrs = permute(interp1(sfCenters, permute(abs(CDIallSF{3}), [4, 1, 2, 3]), stimTimestamps(1):1/rr:stimTimestamps(end), "linear", "extrap"), [2, 3, 4, 1]);

%% Wavelet transform --> scalogram
% fb = cwtfilterbank('SignalLength', numChunks, 'SamplingFrequency', chunkRate, 'Wavelet', 'amor', 'Boundary', 'reflection'); % , 'TimeBandwidth', 20
% 
% % test = cwt(squeeze(PDIallSF{3}(40, 40, 40, :)), 'amor', chunkRate);
% % [test, faxis] = cwt(squeeze(PDIallSF{3}(40, 40, 40, :)), 'FilterBank', fb);
% 
% if iscell(PDIT)
%     PDIallSF_stacked = single(reshape(PDIT{3}, [num_voxels, numChunks]));
% else
%     PDIallSF_stacked = single(reshape(PDIT, [num_voxels, numChunks]));
% end
% [~, faxis] = cwt(squeeze(PDIallSF_stacked(1, :)), 'FilterBank', fb); num_freqs = length(faxis);
% % num_freqs = 48; warning('hard coded num_freqs')
% 
% 
% PDI_scalogram = zeros([num_voxels, num_freqs, numChunks], 'single');
% tic
% for vi = 1:num_voxels
% % for vi = 1:1
%     PDI_scalogram(vi, :, :) = cwt(squeeze(PDIallSF_stacked(vi, :)), 'FilterBank', fb);
% end
% toc

%% Accelerated scalogram code - PDI (RESAMPLED)
% Downsample
sampleRate_target = 2; % Target resampled rate [Hz]
warning('chunkRate is being rounded')
sampleRate_orig = round(chunkRate);
PDIT_rs = resample(PDIT - mean(PDIT, fDim), sampleRate_target, sampleRate_orig, 'Dimension', fDim);  % low-pass + downsample along time
fs_rs = chunkRate * sampleRate_target/sampleRate_orig;
t_rs  = chunkStarts(1:1/(sampleRate_target/sampleRate_orig):end);                              % matching time axis


% fb = cwtfilterbank('SignalLength', numChunks, 'SamplingFrequency', chunkRate, 'Wavelet', 'amor', 'Boundary', 'reflection');
%   Optional, big speedup + memory saving if you only care about the LFO band:
%   ..., 'FrequencyLimits', [fLow fHigh])
fLow = 0.01;
fHigh = 0.4;
fb = cwtfilterbank('SignalLength', size(PDIT_rs, fDim), 'SamplingFrequency', fs_rs, 'Wavelet', 'amor', 'Boundary', 'reflection', 'FrequencyLimits', [fLow, fHigh]);



cwtOutput = "complex";     % "complex" (phase kept) | "abs" | "abs2"; abs is ~2x faster and half the memory
% cwtOutput = 'abs'

[PDI_rs_scalogram, faxis_cwt] = scalogram_accel(PDIT_rs, fs_rs, fLow, fHigh, cwtOutput);

voxelSpectrogramGUI(PDI_rs_scalogram, PDIA.^0.5, 'Time', t_rs, 'Freq', faxis_cwt, 'Colormap', 'turbo', 'Timecourse', PDIT_rs)

% useGPU    = gpuDeviceCount > 0;
% chunkSize = 5000;      % voxels per batch; lower this if the GPU/RAM runs out
% 
% SP = cwtPrepare(fb, 'single');                                      % filters pulled out once (self-checks against cwt)
% faxis = SP.faxis; num_freqs = numel(faxis);
% if useGPU, SP.psiT = gpuArray(SP.psiT); end
% 
% voxelsToRun = 1:num_voxels;           % e.g. replace with find(brainMask(:)) to skip voxels outside the brain
% if cwtOutput == "complex", outCls = complex(zeros(1, 'single')); else, outCls = zeros(1, 'single'); end
% 
% if iscell(PDIT)
%     PDIT_stacked = single(reshape(PDIT{3}, [num_voxels, numChunks])).'; % [time x voxels], time down the columns
% else
%     PDIT_stacked = single(reshape(PDIT, [num_voxels, numChunks])).';
% end
% 
% % Allocate the final array directly in [voxel x time x freq] order (voxels not in voxelsToRun stay 0).
% % NOTE: if the old per-voxel loop above was run, its PDI_scalogram is still in memory: this line briefly
% % needs both. Run `clearvars PDI_scalogram` first if RAM is tight (and you don't need it for comparison).
% PDI_scalogram = zeros(num_voxels, numChunks, num_freqs, 'like', outCls);
% 
% for s = 1:chunkSize:numel(voxelsToRun)
%     ii = s:min(s+chunkSize-1, numel(voxelsToRun));
%     Xc = PDIT_stacked(:, voxelsToRun(ii));
%     if useGPU, Xc = gpuArray(Xc); end
%     % cwtBatchedCore returns [time x voxel x freq]; permute just this chunk to [voxel x time x freq] and
%     % write it straight into the final array, so a second full-size copy is never made
%     PDI_scalogram(voxelsToRun(ii), :, :) = permute(gather(cwtBatchedCore(Xc, SP, cwtOutput)), [2 1 3]);
% end
% 
% % Reshape to ny, nx, nz, nT, num_freqs (reshape is free: no copy)
% PDI_scalogram = reshape(PDI_scalogram, [vs, numChunks, num_freqs]);


%% Accelerated scalogram code - PDI
% fb = cwtfilterbank('SignalLength', numChunks, 'SamplingFrequency', chunkRate, 'Wavelet', 'amor', 'Boundary', 'reflection');
%   Optional, big speedup + memory saving if you only care about the LFO band:
%   ..., 'FrequencyLimits', [fLow fHigh])
fLow = 0.01;
fHigh = 0.4;
fb = cwtfilterbank('SignalLength', numChunks, 'SamplingFrequency', chunkRate, 'Wavelet', 'amor', 'Boundary', 'reflection', 'FrequencyLimits', [fLow, fHigh]);


% cwtOutput = "complex";     % "complex" (phase kept) | "abs" | "abs2"; abs is ~2x faster and half the memory
cwtOutput = 'abs'
useGPU    = gpuDeviceCount > 0;
chunkSize = 5000;      % voxels per batch; lower this if the GPU/RAM runs out

SP = cwtPrepare(fb, 'single');                                      % filters pulled out once (self-checks against cwt)
faxis = SP.faxis; num_freqs = numel(faxis);
if useGPU, SP.psiT = gpuArray(SP.psiT); end

voxelsToRun = 1:num_voxels;           % e.g. replace with find(brainMask(:)) to skip voxels outside the brain
if cwtOutput == "complex", outCls = complex(zeros(1, 'single')); else, outCls = zeros(1, 'single'); end

if iscell(PDIT)
    PDIT_stacked = single(reshape(PDIT{3}, [num_voxels, numChunks])).'; % [time x voxels], time down the columns
else
    PDIT_stacked = single(reshape(PDIT, [num_voxels, numChunks])).';
end

% Allocate the final array directly in [voxel x time x freq] order (voxels not in voxelsToRun stay 0).
% NOTE: if the old per-voxel loop above was run, its PDI_scalogram is still in memory: this line briefly
% needs both. Run `clearvars PDI_scalogram` first if RAM is tight (and you don't need it for comparison).
PDI_scalogram = zeros(num_voxels, numChunks, num_freqs, 'like', outCls);

for s = 1:chunkSize:numel(voxelsToRun)
    ii = s:min(s+chunkSize-1, numel(voxelsToRun));
    Xc = PDIT_stacked(:, voxelsToRun(ii));
    if useGPU, Xc = gpuArray(Xc); end
    % cwtBatchedCore returns [time x voxel x freq]; permute just this chunk to [voxel x time x freq] and
    % write it straight into the final array, so a second full-size copy is never made
    PDI_scalogram(voxelsToRun(ii), :, :) = permute(gather(cwtBatchedCore(Xc, SP, cwtOutput)), [2 1 3]);
end

% Reshape to ny, nx, nz, nT, num_freqs (reshape is free: no copy)
PDI_scalogram = reshape(PDI_scalogram, [vs, numChunks, num_freqs]);

%% Accelerated scalogram code - CBV index
% fb = cwtfilterbank('SignalLength', numChunks, 'SamplingFrequency', chunkRate, 'Wavelet', 'amor', 'Boundary', 'reflection');
%   Optional, big speedup + memory saving if you only care about the LFO band:
%   ..., 'FrequencyLimits', [fLow fHigh])
fLow = 0.01;
fHigh = 0.4;
cwtOutput = "complex";     % "complex" (phase kept) | "abs" | "abs2"; abs is ~2x faster and half the memory

rCBVT = (CBVT - mean(CBVT, fDim))./ mean(CBVT, fDim); % Relative change in CBV vs. its temporal mean

[CBV_scalogram, faxis_cwt] = scalogram_accel(CBVT, chunkRate, fLow, fHigh, cwtOutput); % faxis_cwt: CWT frequency axis [Hz]
[rCBV_scalogram, faxis_cwt] = scalogram_accel(rCBVT, chunkRate, fLow, fHigh, cwtOutput); % faxis_cwt: CWT frequency axis [Hz]
voxelSpectrogramGUI(CBV_scalogram, CBVA, 'Freq', faxis_cwt, 'Colormap', 'turbo', 'Timecourse', CBVT)
voxelSpectrogramGUI(rCBV_scalogram, CBVA, 'Freq', faxis_cwt, 'Colormap', 'turbo', 'Timecourse', rCBVT)

%% Make a spectrogram of PDI
vs = [length(voxelRange{1}), length(voxelRange{2}), length(voxelRange{3})]; % Volume size [voxels]
% FOR NOW: assume the superframe rate is constant
% sfRate = 1/median(diff(sfStarts)); % Superframe rate [Hz]

ws = 20; % Window size (number of samples to include) for the sliding FFT
nw = RFcount - ws + 1; % Number of windows to compute the FFT over (max possible)

fftLen = ws; % FFT length (adjust if needed)

faxis = (-floor(fftLen/2):ceil(fftLen/2)-1) * chunkRate / fftLen; % fftshifted FFT bin frequencies [Hz] (zero at index floor(fftLen/2)+1)

s = zeros([vs, nw, fftLen], 'single');

for wi = 1:nw % Go through windows and calculate the spectrogram
    s(:, :, :, wi, :) = fftshift(fft(PDIT{3}(:, :, :, wi:wi+ws-1), fftLen, fDim), fDim); % shift only the frequency dim, not the spatial dims
end

figure; imagesc(sfStarts(1:nw), faxis, abs(squeeze(s(40, 40, 40, :, :)))'); axis xy; xlabel('Time [s]'); ylabel('Frequency [Hz]')

%% Inspect the spectrogram per voxel
% voxelSpectrogramGUI(s, PDIA{3}.^0.5, 'Time', sfStarts(1:nw), 'Freq', faxis, 'Colormap', 'turbo')
% voxelSpectrogramGUI(PDI_scalogram, PDIA{3}.^0.5, 'Time', sfStarts, 'Freq', faxis, 'Colormap', 'turbo')
voxelSpectrogramGUI(PDI_scalogram, PDIA.^0.5, 'Time', chunkCenters, 'Freq', faxis, 'Colormap', 'turbo', 'Timecourse', PDIT)
voxelSpectrogramGUI(CBV_scalogram, CBVA, 'Time', chunkCenters, 'Freq', faxis, 'Colormap', 'turbo', 'Timecourse', CBVT)

%% Extract individual vessels
% CBVA is computed above. To run this section on its own, load it (first save it
% with: save([PDpath, 'PDIA_CBVA.mat'], 'PDIA', 'CBVA'))
if ~exist('CBVA', 'var')
    load([PDpath, 'PDIA_CBVA.mat'], 'PDIA', 'CBVA')
end

voxelSizeMm = abs([median(diff(x_mm)), median(diff(y_mm)), median(diff(z_mm))]); % [x, y, z] voxel size [mm]

% Parameters tuned on the 11-20-2026 AZ07 dataset (see extractVessels3D.m).
% 'Threshold' is the main knob: 0.6 finds more vessels, with more false positives.
% (Previous call: vesselAngle3D(CBVA, 1:0.5:5, [1 1 1], 0.5, true, 0.01, 1, 3))
[vessels, ves_info] = extractVessels3D(CBVA, voxelSizeMm, 'LocalNormMm', 1.15, 'Gamma', 1, ...
    'SigmasMm', 0.075:0.025:0.2, 'Tau', 0.75, 'Threshold', 0.7, ...
    'MinBranchMm', 0.4, 'MinLengthMm', 0.4, 'MinContrast', 1.2);
vesselness = ves_info.vesselness;
vesselMask = ves_info.vesselMask;
fprintf('%d vessels detected\n', numel(vessels))

figure; imagesc(squeeze(max(vesselness, [], 1))'); colormap parula; colorbar; title('Vesselness probability')

% Browse the vessels in 3D
vesselBrowserGUI(vessels, CBVA, 'Coords', {x_mm, y_mm, z_mm})

%% Plot the phase of each voxel, averaged over some frequency band
% Average after taking the angle
test = squeeze(PDI_rs_scalogram(29, 40, 17, :, :));
a = angle(test);

figure; plotScalogramPhase(t_rs, faxis_cwt, a)

%% Go through 'vessels' as detected by the vesselness filter and get the average phase

vesselInd = 27;
tempCoords = vessels(vesselInd).coordsDim123;
tempStart = tempCoords(1, :);
tempEnd = tempCoords(end, :);
tempPhaseStart = angle(squeeze(PDI_rs_scalogram(tempStart(1), tempStart(2), tempStart(3), :, :)));
tempPhaseEnd = angle(squeeze(PDI_rs_scalogram(tempEnd(1), tempEnd(2), tempEnd(3), :, :)));

tempPhaseStart_ur = unwrap(angle(squeeze(PDI_rs_scalogram(tempStart(1), tempStart(2), tempStart(3), :, :))));
tempPhaseEnd_ur = unwrap(angle(squeeze(PDI_rs_scalogram(tempEnd(1), tempEnd(2), tempEnd(3), :, :))));


figure; plotScalogramPhase(t_rs, faxis_cwt, tempPhaseStart)
figure; plotScalogramPhase(t_rs, faxis_cwt, tempPhaseEnd)

f_ind = find(double(faxis_cwt) <= 0.1); f_ind = f_ind(1);

tempDiff = (tempPhaseStart_ur - tempPhaseEnd_ur); % Phase difference between the start and end point
% figure; plot(tempDiff) % Plot phase difference at the frequency corresponding to f_ind
figure; plotScalogramPhase(t_rs, faxis_cwt, tempDiff); title("Difference in unwrapped phase for start and end of vessel #" + num2str(vesselInd))

%% Plot peak frequency (per voxel) over time
% Peak frequency = the CWT frequency with the largest scalogram magnitude, at each voxel and time point.
% NOTE: use the CWT frequency axis (faxis_cwt, from scalogram_accel), NOT 'faxis', which the
% "Make a spectrogram of PDI" section overwrites with the sliding-FFT bin frequencies.
% [rCBV_peakVals, rCBV_peakFreqInds] = max(abs(rCBV_scalogram), [], 5); % both [ny, nx, nz, nT]
% rCBV_peakFreqs = faxis_cwt(rCBV_peakFreqInds); % [Hz], [ny, nx, nz, nT]

[CBV_peakVals, CBV_peakFreqInds] = max(CBV_scalogram, [], 5); % both [ny, nx, nz, nT]
CBV_peakFreqs = faxis_cwt(CBV_peakFreqInds); % [Hz], [ny, nx, nz, nT]

% Mask out voxels/times where there is no real oscillation (the peak of a noise-only scalogram is meaningless).
% Keep voxels whose time-averaged peak magnitude is above the pfPrctile-th percentile across voxels (tune this).
% pfPrctile = 50;
% meanPeakVal = mean(rCBV_peakVals, 4);
% pfMask = meanPeakVal > prctile(meanPeakVal(:), pfPrctile); % [ny, nx, nz]
% rCBV_peakFreqs_masked = rCBV_peakFreqs;
% rCBV_peakFreqs_masked(repmat(~pfMask, [1, 1, 1, size(rCBV_peakFreqs, 4)])) = NaN; % NaN is ignored by min/max in the tiff stack code

CBV_peakFreqs_masked = CBV_peakFreqs;
CBV_mask = CBVA < 0.2;
CBV_peakFreqs_masked(repmat(CBV_mask, [1, 1, 1, size(CBV_peakFreqs_masked, 4)])) = NaN;

% Quick looks:
% 1) Time-averaged peak frequency map (MIP over y of the masked volume)
figure; imagesc(squeeze(max(mean(rCBV_peakFreqs_masked, 4, 'omitnan'), [], 1))'); axis image; colormap turbo
cb = colorbar; cb.Label.String = 'Mean peak frequency [Hz]'; xlabel('x'); ylabel('z')
% 2) Distribution of peak frequencies over the masked voxels and all time points
figure; histogram(rCBV_peakFreqs_masked(~isnan(rCBV_peakFreqs_masked)), 50); xlabel('Peak frequency [Hz]'); ylabel('Count')

%% MIP test
% test = permute(squeeze(max(CBV_peakFreqs, [], 1));
% generateTiffStack_acrossframes(rCBV_peakFreqs_masked, [8.8, 8.8, 5.7], 'turbo', 1:80)
generateTiffStack_acrossframes(CBV_peakFreqs_masked, [8.8, 8.8, 5.7], 'turbo', 1:80)

%% Test: get the (non-normalized) scalogram magnitude within some frequency band and plot
fboi = [0.05, 0.15]; % frequency band of interest [Hz]
fmask = faxis_cwt >= fboi(1) & faxis_cwt <= fboi(2);

% CBV_SP_fboi = squeeze(sum(CBV_scalogram(:, :, :, :, fmask), 5));% CBV scalogram power within the frequency band of interest, over time
CBV_SP_fboi = mean(abs(CBV_scalogram(:, :, :, :, fmask)).^1, 5);
% CBVA as vasculature template...
% generateTiffStack_acrossframes(CBV_SP_fboi, [8.8, 8.8, 5.7], 'turbo', 1:80)
% generateTiffStack_acrossframes_resizefix(CBV_SP_fboi, [8.8, 8.8, 5.7], 'turbo', 1:80, [], 95)

% Spatial smoothing test
% gk = [1 1 2]; % spatial sigma - Gaussian kernel [voxels]
% CBV_SP_fboi_smoothed = CBV_SP_fboi;
% for ti = 1:size(CBV_SP_fboi, 4)
%     CBV_SP_fboi_smoothed(:, :, :, ti) = imgaussfilt3(CBV_SP_fboi(:,:,:,ti), gk);
% end   % imgaussfilt3 is 3D-only
% Temporal smoothing test
% CBV_SP_fboi_smoothed = smoothdata(CBV_SP_fboi, 4, 'gaussian', round(10*chunkRate));  % ~10 s temporal window, tune to your band