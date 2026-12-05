% Check Time tags, from compressed RF data (RFc-<file #>.mat, saved by RCA_compressRF_loop.m)
% Counterpart of readRFTimeTags_fastsave.m, which reads the .rf files.
%
% The time tag is in the first 2 samples of each frame's first acquisition. In the compressed RcvData
% (# samples per acquisition, 2*na, numElements, # frames) those are RcvData(1:2, 1, :, frame). Only the receive channels of
% that acquisition are kept: the numElements row elements, so the channel dimension here is numElements (128), not
% numRcvChannels (256). Channel k is raw channel P.Trans.Connector(numElements + k). Only those samples are read from each file.
%
% Output, saved in the RFc folder like readRFTimeTags_fastsave's:
%   RFtimeTags               (# frames per superframe, # elements, # superframes) [s]
%   RFTimeTags_allSFStacked  (# elements, # frames per superframe * # superframes) [s]
%   RFcount                  # of files
%   fileNumbers              file # of each superframe
% The file is RFTimeTagsPerChannel.mat. The evoked response scripts take superframe k to be file # k-1, so if the folder's file
% numbers are not 0, 1, 2, ... (e.g., only some files were compressed), it is saved as RFTimeTagsPerChannel_partial.mat
% instead, to not be used by them by mistake.

clearvars
% close all

%% Find the compressed RF files
FilePath = uigetdir('D:\', 'Select the compressed RF data path (RFc-*.mat)');
if isequal(FilePath, 0), error('No folder selected.'), end

fc = dir(fullfile(FilePath, 'RFc-*.mat'));
tok = regexp({fc.name}, '^RFc-(\d+)\.mat$', 'tokens', 'once');
isC = ~cellfun(@isempty, tok);
fc = fc(isC);
fileNumbers = cellfun(@(t) str2double(t{1}), tok(isC));
[fileNumbers, order] = sort(fileNumbers); % numeric order (dir gives 0, 1, 10, 11, ..., 2)
fc = fc(order);
RFcount = numel(fc);
if RFcount == 0
    error('No RFc-<file #>.mat files in %s', FilePath)
end

%% Main Loop
for iFile = 1:RFcount
    fileName = fullfile(FilePath, fc(iFile).name);
    disp(['Loading time tags: ', fc(iFile).name]);

    m = matfile(fileName); % partial loading: only the first 2 samples of each frame's first acquisition
    sz = size(m, 'RcvData');
    sz(end+1 : 4) = 1; % a single frame file has no 4th dimension
    if iFile == 1
        numElements = sz(3);
        numFrames = sz(4);
        RFtimeTags = zeros(numFrames, numElements, RFcount);
    elseif sz(3) ~= numElements || sz(4) ~= numFrames
        error('%s has %d elements and %d frames, but %s has %d and %d', fc(iFile).name, sz(3), sz(4), fc(1).name, numElements, numFrames)
    end

    if numFrames > 1
        W = m.RcvData(1:2, 1, :, :);
    else
        W = m.RcvData(1:2, 1, :);
    end
    RFtimeTags(:, :, iFile) = readTimeTags(reshape(W, 2, numElements, numFrames));
end

RFTimeTags_allSFStacked = reshape(permute(RFtimeTags, [2, 1, 3]), [numElements, numFrames*RFcount]); % Save a version of the RF timetags where all the frames are stacked

%% Plot Time tags
figure; imagesc(RFTimeTags_allSFStacked); xlabel('Frame number'); ylabel('Element (channel) number'); cb = colorbar; cb.Label.String = 'Time tag [s]';
figure; plot(RFTimeTags_allSFStacked(1, :)); xlabel('Frame number'); ylabel('Time tag for element 1 [s]')

%% Save the (RF) frame timing data
if isequal(fileNumbers, 0:RFcount-1)
    saveName = 'RFTimeTagsPerChannel.mat';
else
    saveName = 'RFTimeTagsPerChannel_partial.mat';
    warning(['The file numbers are not 0, 1, 2, ... (%d files, numbers %d to %d), which the evoked response scripts assume. ' ...
        'Saving as %s'], RFcount, fileNumbers(1), fileNumbers(end), saveName)
end
saveFile = fullfile(FilePath, saveName);

% The RFc folder can be the raw data folder, which may already have the time tags read from the .rf files (all channels)
doSave = true;
if exist(saveFile, 'file') == 2
    doSave = strcmp(questdlg(sprintf('%s already exists in this folder. Overwrite it?', saveName), 'Save time tags', ...
        'Overwrite', 'Keep the old one', 'Keep the old one'), 'Overwrite');
end
if doSave
    save(saveFile, 'RFtimeTags', 'RFTimeTags_allSFStacked', 'RFcount', 'fileNumbers')
    fprintf('Saved %s\n', saveFile)
else
    fprintf('Not saved, kept the old %s\n', saveName)
end

%% Helper Functions
% Output the RF time tags (# frames x # channels), from the first 2 samples: W is (2, # channels, # frames), int16
function [timeTags] = readTimeTags(W)

    % time tag is 32 bit unsigned integer value, with 16 LS bits in sample 1 and 16 MS bits in sample 2. The samples are
    % signed int16, so negative values are translated to their unsigned equivalents
    W = double(W);
    W(W < 0) = W(W < 0) + 65536;
    tStamp = W(1, :, :) + 65536 * W(2, :, :);

    % the 32 bit time tag counter increments every 25 usec, so we have to scale
    % by 25 * 1e-6 to convert to a value in seconds
    timeTags = permute(tStamp, [3, 2, 1]) / 4e4;

end
