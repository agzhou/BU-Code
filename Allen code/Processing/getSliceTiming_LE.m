% Start times of the windows ("slices") in the block files of RCA_rcabeam_recon_and_proc_LE.m, in the order the files are given. The
% windows can overlap, and there can be fewer of them at the end of a run of files, so take them from the files instead of assuming
% back-to-back windows
%
% Inputs:
%   PDpath          folder with the fUSdata-block-*.mat files (ending in a file separator)
%   blockFilenames  cell array of their names, in order
%   P               acquisition parameters
%   frameTimes      time [s] of every frame of the acquisition (from the RF time tags, averaged across channels)
% Outputs (row vectors, one entry per window):
%   sliceStarts       time of the window's first frame, frameTimes(sliceStartFrames)
%   sliceStartFrames  index of the window's first frame in frameTimes

function [sliceStarts, sliceStartFrames] = getSliceTiming_LE(PDpath, blockFilenames, P, frameTimes)

    if isfield(P, 'fsFileName') % FastSave file numbers start at 0, the others at 1
        fileOffset = 0;
    else
        fileOffset = 1;
    end

    sliceStartFrames = [];
    for bi = 1:numel(blockFilenames)
        m = matfile([PDpath, blockFilenames{bi}]);
        if ~isempty(who(m, 'sliceStartFrameAcq'))
            frames = m.sliceStartFrameAcq;
        else % saved before sliceStartFrameAcq: sliceStartFrame counts from the start of the block
            fileNumbers = m.fileNumbers;
            frames = (fileNumbers(1) - fileOffset) * P.numFramesPerBuffer + m.sliceStartFrame;
        end
        sliceStartFrames = [sliceStartFrames, reshape(frames, 1, [])]; %#ok<AGROW>
    end
    sliceStarts = reshape(frameTimes(sliceStartFrames), 1, []);

end
