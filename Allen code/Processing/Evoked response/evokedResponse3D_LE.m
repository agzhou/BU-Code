%% Description: processing for 3D fUS data, in an evoked response experimental paradigm
% (Long Ensemble version)

% stimType = 'visual'; % Add this to a user prompt later
% % stimType = 'air puff';
% numBlocks = 71; % Add this to a user prompt later
% warning('stimType and numBlocks are currently hard coded')

userPrompt = {"Stimulus type ('air puff', 'visual')", 'Start block', 'End block'};
promptDefaults = {'visual', '1', ''};
promptUserInput = inputdlg(userPrompt, 'Input Parameters', 1, promptDefaults);
stimType = promptUserInput{1};
startBlock = str2double(promptUserInput{2});
endBlock = str2double(promptUserInput{3});
clearvars filesToFitPrompt filesToFitDefaults filesToFitUserInput
numBlocks = endBlock - startBlock + 1;

% Names of the block files
% blocksToUse = 1:numBlocks;
blocksToUse = startBlock:endBlock;

slicesPerBlock = P.numFramesPerBuffer*blockSize/sliceLen * sliceLen/sliceStep;
warning('Check the slicesPerBlock calculation')

%% Add the Processing folder (and subfolders) to path
codeDir = cd;
codeDir_split = split(string(codeDir), filesep);
% AllenVerasonicsCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "Allen code"))), '\') + "\Verasonics");
AllenProcessingCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "BU-Code"))), '\') + "\Allen Code\Processing\");
addpath(genpath(AllenProcessingCodePath))

%% Choose processed data directory, params, and RF timetags data file
if ~exist('PDpath', 'var')
    PDpath = uigetdir('D:\Allen\Data\', 'Select the Processed data path');
    PDpath = [PDpath, '\'];
end

if ~exist('FRpath', 'var')
    FRpath = uigetdir(PDpath, 'Select the vUS fit results data path');
    FRpath = [FRpath, '\'];
end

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

% Load trigger (stimulus) data: triggerData.mat
% if ~exist('inScanData', 'var')
if isequal(stimType, 'air puff')
    % Choose and load the RFTimeTagsPerChannel.mat file (from the acquisition and running readRFTimeTags.m)
    [triggerData_filename, triggerData_pathname, ~] = uigetfile('*.mat', 'Select the trigger data file', [PDpath, '..\triggerData.mat']);
    load([triggerData_pathname, triggerData_filename])
end

clearvars params_filename params_pathname RFTT_filename RFTT_pathname triggerData_filename triggerData_pathname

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

vs = [length(voxelRange{1}), length(voxelRange{2}), length(voxelRange{3})]; % Volume size [voxels]

%% Adjust RF timetags
% Create RF timetag-per-superframe vector and subtract so it starts at 0.
%   RFtimeTags is a (# frames per superframe, # channels, # superframes matrix of RF time tags, in seconds, of the start of each frame's acquisition.
RFTT_start = min(RFtimeTags, [], 'all'); % Get the first timetag value to subtract from the rest, so it starts from 0
channelDim = 2;
RFTT = squeeze(mean(RFtimeTags - RFTT_start, channelDim)); % Also collapse the channel dimension, since time tags should be the same across channels
sfStarts = RFTT(1, :).'; % Superframe start times [s]

% Names of the block files
% blocksToUse = 1:numBlocks;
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

% Start times of the newly sliced chunks of frames (after blockwise processing). The chunks can overlap, so they are read from the block files
RFTimeTags_allSFStacked_avg = mean(RFTimeTags_allSFStacked, 1);
[sliceStarts, sliceStartFrames] = getSliceTiming_LE(PDpath, blockFilenames, P, RFTimeTags_allSFStacked_avg - RFTT_start); % [s], zeroed to the first time

if isequal(stimType, 'air puff') % For the air puff, there is a marker output, so use that
    % Crop the stimulus (air puff) signal so it's aligned with the start of data
    % acquisition
    analogHigh = 2; % Trigger value past which we treat the signal as 'on'
    indFirstOn = find(inScanData > analogHigh, 1, 'first') - 1; % Index (in DAQ samples) at which the first stim 'on' starts
    % indSFStart_DAQunits = indFirstOn - P.apis.delay_time_ms/1e3 * P.daqrate; % Index (in DAQ samples) at which the data acquisition started
    indSFStart_DAQunits = round(P.vts.delay_s * P.daqrate) + 1; % TESTING
    stim = inScanData(indSFStart_DAQunits:end); % Crop the stim/trigger data to start when the data acquisition started
    stimTimestamps = timeStamp(indSFStart_DAQunits:end); stimTimestamps = stimTimestamps - stimTimestamps(1); % Cropped timestamps for the stim/trigger data
    % stimOnsetTimestamps = ((0:P.numTrials-1).' .* P.apis.seq_length_s) + P.apis.delay_time_ms/1e3; % Time [s] at the stim onset for each trial (assumes repeated trials of the same structure)
    stimOnsetTimestamps = 1 + ((0:P.numTrials-1).' .* P.apis.seq_length_s) + P.apis.delay_time_ms/1e3; % Time [s] at the stim onset for each trial (assumes repeated trials of the same structure)
    stimEndTimestamps = stimOnsetTimestamps + P.apis.stim_length_s; % Time [s] at the stim ends for each trial (assumes repeated trials of the same structure)
    % clearvars inScanData timeStamp
elseif isequal(stimType, 'visual') % For visual stim, there is no marker output, so use the input trigger signal
    % Crop the stimulus (air puff) signal so it's aligned with the start of data
    % acquisition
    analogHigh = 2; % Trigger value past which we treat the signal as 'on'
    indFirstOn = find(P.Mcr_fcp.apis.signal > analogHigh, 1, 'first') - 1; % Index (in DAQ samples) at which the first stim 'on' starts
    % indSFStart_DAQunits = indFirstOn - P.apis.delay_time_ms/1e3 * P.daqrate; % Index (in DAQ samples) at which the data acquisition started
    indSFStart_DAQunits = round(P.vts.delay_s * P.daqrate) + 1; % TESTING
    stim = P.Mcr_fcp.apis.signal(indSFStart_DAQunits:end); % Crop the stim/trigger data to start when the data acquisition started
    timeStamp = 0:1/P.daqrate:(length(P.Mcr_fcp.apis.signal)-1)/P.daqrate;
    stimTimestamps = timeStamp(indSFStart_DAQunits:end); stimTimestamps = stimTimestamps - stimTimestamps(1); % Cropped timestamps for the stim/trigger data
    % stimOnsetTimestamps = ((0:P.numTrials-1).' .* P.apis.seq_length_s) + P.apis.delay_time_ms/1e3; % Time [s] at the stim onset for each trial (assumes repeated trials of the same structure)
    stimOnsetTimestamps = 1 + ((0:P.numTrials-1).' .* P.apis.seq_length_s) + P.apis.delay_time_ms/1e3; % Time [s] at the stim onset for each trial (assumes repeated trials of the same structure)
    stimEndTimestamps = stimOnsetTimestamps + P.apis.stim_length_s; % Time [s] at the stim ends for each trial (assumes repeated trials of the same structure)
    % clearvars inScanData timeStamp

else
    error('Stim type not recognized')
end

% Visualize stim and superframe times
figure
plot(stimTimestamps, stim)
maxValue = max(stim); % max value of the stim, for shading
minValue = min(stim);
yshade = [maxValue, minValue, minValue, maxValue]; % Go top right and clockwise for the shading patch vertices
% sfWidth = P.numFramesPerBuffer/P.frameRate; % Duration of a superframe [s]
sliceWidth = sliceLen/frameRate; % Duration of a slice [s]
hold on
% for sftt = sfStarts.'
%     xshade = [sftt + sfWidth, sftt + sfWidth, sftt, sftt];
%     patch(xshade, yshade, 'g', 'FaceAlpha', .3) % Plot the shaded region
% end
for slicett = sliceStarts
    xshade = [slicett + sliceWidth, slicett + sliceWidth, slicett, slicett];
    patch(xshade, yshade, 'g', 'FaceAlpha', .3) % Plot the shaded region
end
clearvars xshade yshade maxValue minValue slicett

% Get superframe center timestamps
% sfCenters = sfStarts + sfWidth / 2;
sliceCenters = sliceStarts + sliceWidth / 2;

% Determine which superframes are present while the stimulus is on

%% Create a struct for all the relevant timing parameters and save
TD = createStruct(RFTT, sfStarts, sliceStartFrames, sliceStarts, sliceCenters, stim, stimTimestamps, stimOnsetTimestamps, stimEndTimestamps); % Processing Parameters ======> adjust as needed

if ~exist('TDsavepath', 'var')
    TDsavepath = uigetdir([PDpath, '..\'], 'Select the path to save the timing data in');
    TDsavepath = [TDsavepath, '\'];
end
save([TDsavepath, 'TD.mat'], 'TD')


%% Calculate vUS (g1 fits) for each pre-computed g1 file
% See main_vUS_3D.m

%% Go through pre-computed data files (for all slices in the experiment) and store
% (NO CELL VERSION)
fDim = 4;

% Load PDI and the CBV index in one pass through the block files, into preallocated arrays (growing them with cat
% copies everything at every block, which took longer than reading the files)
nWindows = numel(sliceStarts); % Total number of windows in these blocks (from getSliceTiming_LE)
nLoaded = 0;
for bi = 1:length(blocksToUse)

    disp("Loading block " + num2str(blocksToUse(bi)))
    B = load([PDpath, blockFilenames{bi}], 'PDI', 'CBVi');
    if bi == 1
        PDIT = zeros([size(B.PDI, 1:3), nWindows], 'like', B.PDI); % PDI across time
        CBVT = zeros([size(B.CBVi, 1:3), nWindows], 'like', B.CBVi); % CBV index across time
    end
    wi = nLoaded + (1:size(B.PDI, 4)); % A block can have fewer windows than the others
    PDIT(:, :, :, wi) = B.PDI;
    CBVT(:, :, :, wi) = B.CBVi;
    nLoaded = wi(end);
end
assert(nLoaded == nWindows, 'Loaded %d windows, expected %d', nLoaded, nWindows)
clearvars B wi nLoaded nWindows
% Average PDI and CDI across slices
PDIA = mean(PDIT, fDim);
% CDIA = mean(CDIallSF, fDim);
% save([PDpath, 'PDIA_CDIA.mat'], "PDIA", "CDIA")
voxelTimeseriesGUI(PDIT, PDIA.^0.5, 'Colormap', 'turbo')

% Load v from vUS fits (read in parallel once, then from a cache; see loadVUSTimeseries.m)
tic
[VT_SG, VT_RCA, CT_C] = loadVUSTimeseries(FRpath, 1:numel(blocksToUse)*slicesPerBlock);
toc

voxelTimeseriesGUI(VT_RCA, mean(VT_RCA, fDim), 'Colormap', 'turbo', 'Clim', [0, 50e-3])

% CBV index timecourses (CBVT) were loaded with PDI above
% voxelTimeseriesGUI({(PDIT - mean(PDIT, fDim)) ./ max(PDIT - mean(PDIT, fDim), [], fDim), CBVT}, PDIA.^0.5, 'Colormap', 'turbo')

% Average CBVi across superframes
CBVA = mean(CBVT, fDim);

PDIT_zm = PDIT - mean(PDIT, fDim);
CBVT_zm = CBVT - mean(CBVT, fDim);
voxelTimeseriesGUI({PDIT_zm ./ max(PDIT_zm, [], fDim), CBVT_zm ./ max(CBVT_zm, [], fDim)}, CBVA, 'Colormap', 'turbo') % Compare PDI and CBV index timecourses
clearvars PDIT_zm CBVT_zm

%% Go through pre-computed data files (for all superframes in the experiment) and store
% (CELL VERSION)
fDim = 4;
% For now, go through only PDI and CDI
% trialsToUse = [1:10];
% for trialInd = trialsToUse
% 
% end
PDIT = cell(3, 1);
CDIallSF = cell(3, 1);
for bi = 1:RFcount

    disp(bi)
    load([PDpath, 'fUSdata-', num2str(bi)], 'PDI', 'CDI')
    for j = 1:3
        PDIT{j} = cat(fDim, PDIT{j}, PDI{j});
        CDIallSF{j} = cat(fDim, CDIallSF{j}, CDI{j});
    end
end
% Average PDI and CDI across superframes
PDIA = cell(3, 1);
CDIA = cell(3, 1);
for j = 1:3
    PDIA{j} = mean(PDIT{j}, fDim);
    CDIA{j} = mean(CDIallSF{j}, fDim);
end
% save([PDpath, 'PDIA_CDIA.mat'], "PDIA", "CDIA")
voxelTimeseriesGUI(PDIT{3}, PDIA{3}.^0.5, 'Colormap', 'turbo')

% Load v from vUS fits
VT_SG = cell(3, 1);
VT_RCA = cell(3, 1);
CT_C = cell(3, 1);
for bi = 1:RFcount

    disp(bi)
    load([FRpath, 'fit_results-', num2str(bi)], 'fit_SG', 'fit_RCA', 'fit_C')
    % for j = 1:3
    for j = 3
        VT_SG{j} = cat(fDim, VT_SG{j}, fit_SG.v);
        VT_RCA{j} = cat(fDim, VT_RCA{j}, fit_RCA.v);
        CT_C{j} = cat(fDim, CT_C{j}, fit_C.C);
    end
end

voxelTimeseriesGUI(VT_RCA{3}, mean(VT_RCA{3}, fDim), 'Colormap', 'turbo')

% Load proxies from tl-fUS fits
CBVT = cell(3, 1);
% CBFSiallSF = cell(3, 1);
for bi = 1:RFcount

    disp(bi)
    load([PDpath, 'tlfUSdata-', num2str(bi)], 'CBVi', 'CBFSi')
    for j = 1:3
        CBVT{j} = cat(fDim, CBVT{j}, CBVi{j});
        % CBFSiallSF{j} = cat(fDim, CBFSiallSF{j}, CBFSi{j});
    end
end
voxelTimeseriesGUI({(PDIT{3} - mean(PDIT{3}, fDim)) ./ max(PDIT{3} - mean(PDIT{3}, fDim), [], fDim), CBVT{3}}, PDIA{3}.^0.5, 'Colormap', 'turbo')

% Average CBVi across superframes
CBVA = cell(3, 1);
% CDIA = cell(3, 1);
for j = 1:3
    CBVA{j} = mean(CBVT{j}, fDim);
end

%% Smoothing test
PDIT_orig = PDIT;
% gk = [2, 2, 4]; % 3D Gaussian smoothing kernel
gk = [1, 1, 2];
if iscell(PDIT)
    for sfi = 1:size(PDIT{3}, fDim)
        PDIT{3}(:, :, :, sfi) = imgaussfilt3(PDIT_orig{3}(:, :, :, sfi), gk);
    
    end
else
    for sfi = 1:size(PDIT, fDim)
        PDIT(:, :, :, sfi) = imgaussfilt3(PDIT_orig(:, :, :, sfi), gk);

    end
end

%% Testing
% [evoked, tGrid, info] = periStimulusAverage(PDIallSF, sfStarts, stimOnsetTimestamps);
% testStim = zeros(size(tGrid));
% testStim(tGrid > 5 & tGrid < 10) = 1;
% voxelTimeseriesGUI({evoked{3}, repmat(permute(testStim, [2, 3, 4, 1]), [size(PDIA{3}), 1])}, PDIA{3}, 'Colormap', 'turbo');

%% Align the timing of the stim and ultrasound acquisition
% cleanStim = zeros(P.apis.seq_length_s * P.numTrials * P.daqrate, 1);
cleanStim = zeros(size(TD.stimTimestamps)); % Vector with 0s when stim is off, and 1 when stim is on
for ti = 1:P.numTrials
    cleanStim(TD.stimTimestamps > TD.stimOnsetTimestamps(ti) & TD.stimTimestamps < TD.stimEndTimestamps(ti)) = 1;
end
figure; plot(stimTimestamps, cleanStim)

%% Test plotting
% test = interp1(stimTimestamps, cleanStim, sfCenters(1:size(PDIallSF{3}, 4)));
% voxelTimeseriesGUI({PDIallSF{3} ./ PDIallSF{3}(:, :, :, 1), 0.9 + 0.2.*repmat(permute(test, [2, 3, 4, 1]), [size(PDIA{3}), 1])}, PDIA{3}.^0.5, 'Colormap', 'turbo')
% 
% [r, z, am] = activationMap3D(PDIallSF{3}./ PDIallSF{3}(:, :, :, 1), test, 1);

%% Resample the data
rr = 2; % Resampling rate [Hz]
% stim_delay = 1; % stim is delayed for 1 second compared to the acquisition start... [s]
stim_delay = stimOnsetTimestamps(1) - P.apis.delay_time_ms/1e3;

stimrs1T = zeros(P.apis.seq_length_s * rr, 1); % Resampled stim for 1 trial
stimrs1T((P.apis.delay_time_ms/1e3 + stim_delay) * rr + 1 : 1 : ((P.apis.delay_time_ms/1e3 + stim_delay) + P.apis.stim_length_s) * rr) = 1;

% PDIallSF(isnan(PDIallSF)) = eps;
if iscell(PDIT)
    PDIrs = permute(interp1(sliceCenters(1:size(PDIT{3}, 4)), permute(PDIT{3}, [4, 1, 2, 3]), stimTimestamps(1):1/rr:stimTimestamps(end), "linear", "extrap"), [2, 3, 4, 1]);
else
    PDIrs = permute(interp1(sliceCenters(1:size(PDIT, 4)), permute(PDIT, [4, 1, 2, 3]), stimTimestamps(1):1/rr:stimTimestamps(end), "linear", "extrap"), [2, 3, 4, 1]);
    % PDIrs = permute(interp1(sliceCenters(1:size(PDIT, 4)), permute(PDIT, [4, 1, 2, 3]), stimTimestamps(1):1/rr:stimTimestamps(end), "linear"), [2, 3, 4, 1]);
end
% CDIrs = permute(interp1(sfCenters, permute(abs(CDIallSF{3}), [4, 1, 2, 3]), stimTimestamps(1):1/rr:stimTimestamps(end), "linear", "extrap"), [2, 3, 4, 1]);

% Calculate trial windows at the resampled rate
trial_windows = cell(P.numTrials, 1);
for ind = 1:numel(trial_windows)
    trial_windows{ind} = (ind - 1)*P.apis.seq_length_s * rr + 1 : 1 : (ind)*P.apis.seq_length_s * rr; % Indices for each trial window, at the resampled rate
end

% Calculate relative changes before trial averaging
trial_PDIrs = cell(size(trial_windows));
trial_rPDIrs = cell(size(trial_windows));
for ind = 1:numel(trial_windows)
    trial_PDIrs{ind} = PDIrs(:, :, :, trial_windows{ind});
    % trial_rPDIrs{ind} = trial_PDIrs{ind} ./ repmat(mean(trial_PDIrs{ind}(:, :, :, 1:P.apis.delay_time_ms/1e3 * rr), 4), [1, 1, 1, size(trial_PDIrs{ind}, 4)]);
    trial_rPDIrs{ind} = trial_PDIrs{ind} ./ repmat(median(trial_PDIrs{ind}(:, :, :, 1:P.apis.delay_time_ms/1e3 * rr), 4), [1, 1, 1, size(trial_PDIrs{ind}, 4)]);
end

% Trial average
trialsToUse = [1:numel(trial_windows)]; % Which trials to keep
% trialsToUse = [1:3, 5, 7, 8, 10];
% trialsToUse = 1:3; % Testing
PDIrs_TA = zeros(vs);
rPDIrs_TA = zeros(vs);
for ind = trialsToUse
    % PDIrs_TA = PDIrs_TA + 1/numel(trialsToUse) .* PDIrs(:, :, :, trial_windows{ind});
    PDIrs_TA = PDIrs_TA + 1/numel(trialsToUse) .* trial_PDIrs{ind};
    rPDIrs_TA = rPDIrs_TA + 1/numel(trialsToUse) .* trial_rPDIrs{ind};
end

% voxelTimeseriesGUI(trial_rPDIrs, PDIA.^0.5, 'Colormap', 'turbo')
% voxelTimeseriesGUI(rPDIrs_TA, PDIA{3}.^0.5, 'Colormap', 'turbo')
% r_rPDIrs_TA = corrCoef3D(rPDIrs_TA, stimrs1T);
[r_rPDIrs_TA, z_rPDIrs_TA, am_rPDIrs_TA] = activationMap3D(rPDIrs_TA, stimrs1T, 1);
volumeViewer(r_rPDIrs_TA)

% voxelTimeseriesGUI(rPDIrs_TA, PDIA, 'Colormap', 'turbo')
voxelTimeseriesGUI(rPDIrs_TA, am_rPDIrs_TA, 'Colormap', 'turbo')
% voxelTimeseriesGUI(trial_rPDIrs(trialsToUse), am_rPDIrs_TA, 'Colormap', 'turbo')
% voxelTimeseriesGUI(rPDIrs_TA, am_rPDIrs_TA, 'Colormap', 'turbo')

figure; imagesc(x_mm, z_mm, squeeze(max(r_rPDIrs_TA, [], 1)).'); colormap jet; xlabel('x'); ylabel('z'); title('r'); daspect([PData.PDelta(1), PData.PDelta(1), PData.PDelta(3)])
figure; imagesc(x_mm, z_mm, squeeze(max(am_rPDIrs_TA, [], 1)).'); colormap jet; xlabel('x'); ylabel('z'); title('am'); daspect([PData.PDelta(1), PData.PDelta(1), PData.PDelta(3)])
% set(gca, 'XDir', 'reverse')
% Overlay the MIP'd activation map (nonzero where z exceeds the threshold) on the averaged power Doppler MIP

% Select coronal MIP (y) range
figure; imagesc(squeeze(max(r_rPDIrs_TA, [], 3))); colormap turbo
[testx, testy] = getpts;
testy = sort(testy); % Sort to be low to high
yrange = floor(testy(1)):ceil(testy(2));
PDIA_MIP = squeeze(max(PDIA, [], 1)).';
am_rPDIrs_MIP = squeeze(max(am_rPDIrs_TA(yrange, :, :), [], 1)).';
r_rPDIrs_MIP = squeeze(max(r_rPDIrs_TA(yrange, :, :), [], 1)).';
rt = 0.1; % r threshold
% overlayActivationMap2D(PDIA_MIP, am_rPDIrs_MIP, x_mm, z_mm, 'Mask', am_rPDIrs_MIP > rt, 'Alpha', 0.7, 'AmapClim', [min(am_rPDIrs_TA, [], 'all'), max(am_rPDIrs_TA, [], 'all')], 'ColorbarLabel', 'am', 'Title', 'Activation map over power Doppler');
overlayActivationMap2D(fliplr(PDIA_MIP), fliplr(am_rPDIrs_MIP), x_mm, z_mm, 'Mask', fliplr(am_rPDIrs_MIP) > rt, 'Alpha', 0.7, 'AmapClim', [min(am_rPDIrs_TA, [], 'all'), max(am_rPDIrs_TA, [], 'all')], 'ColorbarLabel', 'am', 'Title', 'Activation map over power Doppler');
% overlayActivationMap2D(fliplr(PDIA_MIP), fliplr(r_rPDIrs_MIP), x_mm, z_mm, 'Mask', fliplr(r_rPDIrs_MIP) > rt, 'Alpha', 0.7, 'AmapClim', [min(r_rPDIrs_TA, [], 'all'), max(r_rPDIrs_TA, [], 'all')], 'ColorbarLabel', 'am', 'Title', 'Activation map over power Doppler');
overlayActivationMap2D(fliplr(PDIA_MIP), fliplr(r_rPDIrs_MIP), x_mm, z_mm, 'Mask', fliplr(r_rPDIrs_MIP) > rt, 'Alpha', 0.7, 'AmapClim', [0, max(r_rPDIrs_TA, [], 'all')], 'ColorbarLabel', 'r', 'Title', 'Correlation map over power Doppler');

%  TO DO: incorporate the 3D ROI and average timecourse stuff as in
%         test_3D_activation_roi_mask.m, but as a function

%% tl-fUS trial averaging and correlation
% CBVrs = permute(interp1(sfCenters(1:size(CBVT{3}, 4)), permute(CBVT{3}, [4, 1, 2, 3]), stimTimestamps(1):1/rr:stimTimestamps(end), "linear", "extrap"), [2, 3, 4, 1]);
CBVrs = permute(interp1(sliceCenters(1:size(CBVT, 4)), permute(CBVT, [4, 1, 2, 3]), stimTimestamps(1):1/rr:stimTimestamps(end), "linear", "extrap"), [2, 3, 4, 1]);

% Calculate trial windows at the resampled rate
trial_windows = cell(P.numTrials, 1);
for ind = 1:numel(trial_windows)
    trial_windows{ind} = (ind - 1)*P.apis.seq_length_s * rr + 1 : 1 : (ind)*P.apis.seq_length_s * rr; % Indices for each trial window, at the resampled rate
end

% Calculate relative changes before trial averaging
trial_CBVrs = cell(size(trial_windows));
trial_rCBVrs = cell(size(trial_windows));
for ind = 1:numel(trial_windows)
    trial_CBVrs{ind} = CBVrs(:, :, :, trial_windows{ind});
    trial_rCBVrs{ind} = trial_CBVrs{ind} ./ repmat(mean(trial_CBVrs{ind}(:, :, :, 1:P.apis.delay_time_ms/1e3 * rr), fDim), [1, 1, 1, size(trial_CBVrs{ind}, fDim)]);
end

% Trial average
% trialsToUse = [1:numel(trial_windows)]; % Which trials to keep
% trialsToUse = [1:3, 5, 7, 8, 10];
% trialsToUse = 1:3; % Testing
CBVrs_TA = zeros(vs);
rCBVrs_TA = zeros(vs);
for ind = trialsToUse
    CBVrs_TA = CBVrs_TA + 1/numel(trialsToUse) .* trial_CBVrs{ind};
    rCBVrs_TA = rCBVrs_TA + 1/numel(trialsToUse) .* trial_rCBVrs{ind};
end

% voxelTimeseriesGUI(trial_rCBVrs, CBVA, 'Colormap', 'turbo')
[r_rCBVrs_TA, z_rCBVrs_TA, am_rCBVrs_TA] = activationMap3D(rCBVrs_TA, stimrs1T, 1);

% voxelTimeseriesGUI(trial_rCBVrs(trialsToUse), r_rCBVrs_TA, 'Colormap', 'turbo')
volumeViewer(r_rCBVrs_TA)
figure; imagesc(x_mm, z_mm, squeeze(max(r_rCBVrs_TA, [], 1)).'); colormap jet; xlabel('x'); ylabel('z'); title('r'); daspect([PData.PDelta(1), PData.PDelta(1), PData.PDelta(3)])

% overlayActivationMap2D(squeeze(PDIA{3}(41, :, :)).^0.5.', squeeze(r_rCBVirs_TA(41, :, :)).', x_mm, z_mm, 'Mask', squeeze(r_rCBVirs_TA(41, :, :)).' > rt, 'Alpha', 0.7, 'AmapClim', [0.2, 0.8], 'ColorbarLabel', 'r', 'Title', 'Activation map over power Doppler');
% overlayActivationMap2D(fliplr(squeeze(PDIA(41, :, :)).^0.5.'), fliplr(squeeze(r_rCBVirs_TA(41, :, :)).'), x_mm, z_mm, 'Mask', fliplr(squeeze(r_rCBVirs_TA(41, :, :)).') > rt, 'Alpha', 0.7, 'AmapClim', [0.2, 0.8], 'ColorbarLabel', 'r', 'Title', 'Activation map over power Doppler');
% overlayActivationMap2D(fliplr(squeeze(PDIA(41, :, :)).^0.5.'), fliplr(squeeze(am_rCBVirs_TA(41, :, :)).'), x_mm, z_mm, 'Mask', fliplr(squeeze(am_rCBVirs_TA(41, :, :)).') > 0.3, 'Alpha', 0.7, 'AmapClim', [0.1, 0.5], 'ColorbarLabel', 'am', 'Title', 'Activation map over power Doppler');
CBVA_MIP = squeeze(max(CBVA, [], 1)).';
am_rCBVrs_MIP = squeeze(max(am_rCBVrs_TA(yrange, :, :), [], 1)).';
r_rCBVrs_MIP = squeeze(max(r_rCBVrs_TA(yrange, :, :), [], 1)).';
% rt = 0.5; % r threshold
overlayActivationMap2D(fliplr(PDIA_MIP), fliplr(am_rCBVrs_MIP), x_mm, z_mm, 'Mask', fliplr(am_rCBVrs_MIP) > rt, 'Alpha', 0.7, 'AmapClim', [min(am_rCBVrs_TA, [], 'all'), max(am_rCBVrs_TA, [], 'all')], 'ColorbarLabel', 'am', 'Title', 'Activation map over power Doppler');
overlayActivationMap2D(fliplr(PDIA_MIP), fliplr(r_rCBVrs_MIP), x_mm, z_mm, 'Mask', fliplr(r_rCBVrs_MIP) > rt, 'Alpha', 0.7, 'AmapClim', [0, max(r_rCBVrs_TA, [], 'all')], 'ColorbarLabel', 'r', 'Title', 'Correlation map over power Doppler');

%% vUS trial averaging and correlation
% Needs VT_RCA from the "Load v from vUS fits" lines above (one volume per chunk), and rr and stimrs1T from
% "Resample the data"
vUS_T = VT_RCA; % Quantity to analyze: VT_RCA, VT_SG or CT_C
assert(size(vUS_T, 4) == numel(sliceCenters), 'Number of fitted chunks (%d) doesn''t match the chunk timestamps (%d)', size(vUS_T, 4), numel(sliceCenters))

% Resample from the chunk center times. Times outside the data hold the first/last value rather than being extrapolated
tResampled = stimTimestamps(1):1/rr:stimTimestamps(end);
tQuery = min(max(tResampled, sliceCenters(1)), sliceCenters(end));
vUSrs = permute(interp1(sliceCenters, permute(vUS_T, [4, 1, 2, 3]), tQuery, "linear"), [2, 3, 4, 1]);
clearvars vUS_T

% Calculate trial windows at the resampled rate
trial_windows = cell(P.numTrials, 1);
for ind = 1:numel(trial_windows)
    trial_windows{ind} = (ind - 1)*P.apis.seq_length_s * rr + 1 : 1 : (ind)*P.apis.seq_length_s * rr; % Indices for each trial window, at the resampled rate
end

% Which trials to keep. Trials that run past the end of the fitted data are dropped
% trialsToUse = [1:3, 5, 7, 8, 10];
% trialsToUse = 1:numel(trial_windows);
dataEnd = sliceStarts(end) + sliceWidth; % [s]
covered = cellfun(@(w) w(end) <= numel(tResampled) && tResampled(w(end)) <= dataEnd, trial_windows);
if ~all(covered(trialsToUse))
    warning('The fitted data ends at %.1f s: dropping trial(s) %s', dataEnd, mat2str(trialsToUse(~covered(trialsToUse))))
    trialsToUse = trialsToUse(covered(trialsToUse));
end
assert(~isempty(trialsToUse), 'None of the chosen trials is covered by the data')

% Calculate relative changes before trial averaging (voxels that were not fitted become NaN)
trial_vUSrs = cell(size(trialsToUse));
trial_rvUSrs = cell(size(trialsToUse));
for k = 1:numel(trialsToUse)
    trial_vUSrs{k} = vUSrs(:, :, :, trial_windows{trialsToUse(k)});
    trial_rvUSrs{k} = trial_vUSrs{k} ./ mean(trial_vUSrs{k}(:, :, :, 1:P.apis.delay_time_ms/1e3 * rr), 4);
end

% Trial average
vUSrs_TA = zeros(vs);
rvUSrs_TA = zeros(vs);
for k = 1:numel(trialsToUse)
    vUSrs_TA = vUSrs_TA + 1/numel(trialsToUse) .* trial_vUSrs{k};
    rvUSrs_TA = rvUSrs_TA + 1/numel(trialsToUse) .* trial_rvUSrs{k};
end

[r_rvUSrs_TA, z_rvUSrs_TA, am_rvUSrs_TA] = activationMap3D(rvUSrs_TA, stimrs1T, 1);
voxelTimeseriesGUI(trial_rvUSrs, r_rvUSrs_TA, 'Colormap', 'turbo') % One panel per kept trial
volumeViewer(r_rvUSrs_TA)

%% Evoked response analysis: peri-stimulus averaging and GLM
% Both functions take the same data types and timing, all in the same time base (t = 0 is the start of acquisition):
%   - superframe start times (TD.sfStarts), and the superframe duration (sfWidth)
%   - the stim: onset times for the peri-stimulus average, and the full-rate stim waveform (cleanStim) for the GLM
% Each data type is a cell (one per j) of (x, y, z, superframe) arrays; empty cells (e.g. vUS for j = 1, 2) are skipped.
delay_s = P.apis.delay_time_ms/1e3; % Time before the first stim onset [s]

dataTypes = struct();
dataTypes.PDI = PDIT;
% dataTypes.CDI = CDIallSF;
% dataTypes.vUS_SG = VallSF_SG;
% dataTypes.vUS_RCA = VallSF_RCA;
% assert(size(PDIT{3}, 4) == numel(TD.sfStarts), 'Number of superframes in the data (%d) doesn''t match the RF time tags (%d)', size(PDIT{3}, 4), numel(TD.sfStarts))
assert(size(PDIT, 4) == numel(TD.sfStarts), 'Number of superframes in the data (%d) doesn''t match the RF time tags (%d)', size(PDIT, 4), numel(TD.sfStarts))

% Peri-stimulus average of each trial, interpolated onto a common time grid (percent change for PDI, difference from baseline for the signed types)
preTime = min(5, delay_s); % Baseline duration before the stim onset [s] (limited by the time available before the first trial)
postTime = P.apis.seq_length_s - delay_s; % Time after the stim onset [s]; through the end of the trial
% [evoked, tGrid, evokedInfo] = periStimulusAverage(dataTypes, TD.sfStarts, TD.stimOnsetTimestamps, ...
%     'SFWidth', sfWidth, 'Pre', preTime, 'Post', postTime, ...
%     'Normalize', struct('PDI', 'percent', 'default', 'diff'));
[evoked, tGrid, evokedInfo] = periStimulusAverage(dataTypes, sliceStarts, TD.stimOnsetTimestamps, ...
    'SFWidth', sliceWidth, 'Pre', preTime, 'Post', postTime, ...
    'Normalize', struct('PDI', 'percent', 'default', 'diff'));
% evoked.PDI{3} is (x, y, z, # peri-stimulus time points); evokedInfo.sem has the standard error across trials

% GLM: HRF-convolved stim at the DAQ rate, window-averaged over each superframe. Betas in percent change for PDI
% The acquisition can run past the end of the stim recording (the protocol is over, so the stim is off): pad with 'off' so those superframes are used
% nPad = ceil((TD.sfStarts(end) + sfWidth) * P.daqrate) - numel(cleanStim);
nPad = ceil((sliceStarts(end) + sliceWidth) * P.daqrate) - numel(cleanStim);
cleanStimPadded = [cleanStim; zeros(max(nPad, 0), 1)];
hrfPeak = 1; % HRF peak time [s]. The air puff response is fast: in 09-22-2026 AZ07, activation (z-scores) was strongest for peaks of 0.5-1 s, and much weaker for 3 s. Worth sweeping per dataset
[glmRes, glmInfo] = glmActivationMap(dataTypes, TD.sfStarts, cleanStimPadded, ...
    'Fs', P.daqrate, 'SFWidth', sfWidth, 'HRFPeak', hrfPeak, ...
    'Normalize', struct('PDI', 'percent', 'default', 'none'));
% glmRes.PDI{3}.t, .beta, .z, .p, .q are (x, y, z) maps

% Visualize PDI (j = 3): active voxels from the GLM, and their average peri-stimulus time course
jShow = 3;
activeMask = glmRes.PDI{jShow}.q < 0.05 & glmRes.PDI{jShow}.beta > 0; % FDR-corrected, positive activation
figure
subplot(1, 2, 1)
imagesc(squeeze(max(glmRes.PDI{jShow}.z, [], 1)).'); colorbar; axis image
title('GLM z-score (max projection along dim 1)')
subplot(1, 2, 2)
if any(activeMask, 'all')
    evokedPDI = reshape(evoked.PDI{jShow}, [], numel(tGrid)); % (voxels x time)
    plot(tGrid, mean(evokedPDI(activeMask(:), :), 1, 'omitnan'), 'k', 'LineWidth', 1.5) % Mean across active voxels of the trial-averaged response
    hold on
    xline(0, 'g'); xline(P.apis.stim_length_s, 'r') % Stim onset and offset
    xlabel('Time from stim onset [s]'); ylabel('\DeltaPDI [%]')
    title(sprintf('Active voxels (n = %d)', nnz(activeMask)))
    clearvars evokedPDI
else
    title('No active voxels at q < 0.05')
end
% 
% % save([PDpath, 'evokedResponse.mat'], 'evoked', 'tGrid', 'evokedInfo', 'glmRes', 'glmInfo', '-v7.3')
% 
% %% TESTING: get vessel angle from superframe-averaged PDI (or CDI?) maps
% % Load the averaged PDI and CDI maps
% [PDIA_CDIA_filename, PDIA_CDIA_pathname, ~] = uigetfile('*.mat', 'Select the averaged PDI and CDI file');
% load([PDIA_CDIA_pathname, PDIA_CDIA_filename])
% 
% j = 3;
% 
% % USF = 5; % Upsampling factor
% % spacing = [1, 1];
% % sigmas = [1*USF:1:5*USF];
% % tau = 0.5;
% % brightondark = true;
% % vesselnessThreshold = 0.05;
% % minBranchLengthPix = 2*USF;
% % minSegLengthPix = 2*USF;
% % gamma = 0.5;
% % % figure; imagesc(PDIA{j} .^ gamma)
% % PDI_US_j = imresize(PDIA{j}, USF, "bilinear");
% % % figure; imagesc(PDI_US_j .^ gamma)
% % % PDIN = PDI ./ max(PDIN, [], 'all'); % Normalized PDI [0, 1]
% % % [vessels, angleMap, vesselness, vesselMask, segLabel, skel] = vesselAngle2D(abs(unstackData(Vz03, PP)) .* 1, sigmas, spacing, tau, brightondark, vesselnessThreshold, minBranchLengthPix, minSegLengthPix);
% % [vessels, angleMap, vesselness, vesselMask, segLabel, skel] = vesselAngle2D(abs(PDI_US_j .^ gamma), sigmas, spacing, tau, brightondark, vesselnessThreshold, minBranchLengthPix, minSegLengthPix);
% % figure; imagesc(vesselness); axis square
% % figure; imagesc(vesselMask); axis square
% % figure; imagesc(skel); axis square
% % figure; h = imagesc(angleMap); colormap hsv; colorbar; axis square; xlabel('x [mm]'); ylabel('z [mm]'); title('Vessel angle'); set(h, 'AlphaData', ~isnan(angleMap)) % make pixels transparent if the angle = NaN
% 
% spacing = [1, 1, 0.5];
% sigmas = [1:0.5:3];
% tau_va = 0.5;
% brightondark = true;
% vesselnessThreshold = 0.05;
% minBranchLengthPix = 5;
% minSegLengthPix = 3;
% % PDIN = PDI ./ max(PDIN, [], 'all'); % Normalized PDI [0, 1]
% % [vessels, angleMap, vesselness, vesselMask, segLabel, skel] = vesselAngle2D(abs(unstackData(Vz03, PP)) .* 1, sigmas, spacing, tau_va, brightondark, vesselnessThreshold, minBranchLengthPix, minSegLengthPix);
% % [vessels, angleMap, vesselness, vesselMask, segLabel, skel] = vesselAngle2D(abs(PDIA{j}(zrange, xrange) .^ gamma), sigmas, spacing, tau_va, brightondark, vesselnessThreshold, minBranchLengthPix, minSegLengthPix);
% % [vessels, angleMap, vesselness, vesselMask, segLabel, skel] = vesselAngle2D(abs(CDIA{j}(zrange, xrange)), sigmas, spacing, tau_va, brightondark, vesselnessThreshold, minBranchLengthPix, minSegLengthPix);
% [vessels, dir1, dir2, dir3, vesselness, vesselMask, segLabel, skel] = vesselAngle3D(abs(CDIA{j}(:, :, :)), sigmas, spacing, tau_va, brightondark, vesselnessThreshold, minBranchLengthPix, minSegLengthPix);
% % test = CDIA{3}; test(test >0 ) = 0; test = abs(test);
% % [vessels, angleMap, vesselness, vesselMask, segLabel, skel] = vesselAngle2D(test(zrange, xrange), sigmas, spacing, tau_va, brightondark, vesselnessThreshold, minBranchLengthPix, minSegLengthPix);
% % figure; imagesc(squeeze(max(vesselness, [], 1))')
% % figure; imagesc(squeeze(max(vesselMask, [], 1))')
% % figure; imagesc(skel)
% % figure; h = imagesc(angleMap); colormap hsv; colorbar; axis equal; xlabel('x'); ylabel('z'); title('Vessel angle'); set(h, 'AlphaData', ~isnan(angleMap)) % make pixels transparent if the angle = NaN
% % % vesselAngles = deg2rad(angleMap); % Vessel angles [rad]
% % vesselAngles = angleMap; % Vessel angles [deg]
% % 
% % vesselAngleMask = ~isnan(stackData(vesselAngles, PP)); % Mask to avoid NaN voxels in the vessel angle mask
% % 
% % figure; imagesc(CDIA{3}); colormap(VzCmap); axis equal; colorbar
% 
% save([PDpath, 'vesselMask.mat'], 'vesselMask')
