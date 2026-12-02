function [frameRate] = checkFrameRate(P, filepath)
    %% Check the frame rate - hardware could lag behind the nominal one
    % Load RF time tags: RFtimeTags.mat
    % if ~exist('RFtimeTags', 'var')
        % Choose and load the RFTimeTagsPerChannel.mat file (from the acquisition and running readRFTimeTags.m)
        if nargin < 2
            filepath = '';
        end
            
        % [RFTT_filename, RFTT_pathname, ~] = uigetfile([filepath, '*.mat'], 'Select the RF timetags file', ['RFTimeTagsPerChannel.mat']);
        % load([RFTT_pathname, RFTT_filename], 'RFTimeTags_allSFStacked')
        uiopen([filepath, '\RFTimeTagsPerChannel.mat'])
    % end
    
    dt_all = diff(squeeze(mean(RFTimeTags_allSFStacked, 1)), 1); % Difference in frame timetags
    % Keep the intervals inside a superframe. The frames are stacked superframe after superframe, so interval k (frame k to k+1) is
    % between two superframes when k is a multiple of the frames per superframe. (A size threshold from the gap length between
    % superframes does not work when they are back to back, because there is no gap to set it from)
    dt_subframe = dt_all(mod(1:numel(dt_all), P.numFramesPerBuffer) ~= 0);
    dt = mean(dt_subframe);
    frameRate_actual = 1/dt; % Actual frame rate
    
    % Set the downstream-used frameRate to the actual frame rate
    % if abs(P.frameRate - frameRate_actual) > 25
    if abs(P.frameRate - frameRate_actual) > 10
        warning("Nominal frame rate (" + num2str(P.frameRate) + " Hz) was not supported by the hardware during data acquisition. Using the actual frame rate of " + num2str(frameRate_actual) + " Hz instead.")
        frameRate = frameRate_actual;
    else
        frameRate = P.frameRate;
    end
end