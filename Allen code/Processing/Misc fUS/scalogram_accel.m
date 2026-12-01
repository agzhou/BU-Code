% Inputs:
%   volumeOverTime: [y, x, z, time] volume data
%   sampleRate: Temporal sampling rate [Hz]
%   fLow and fHigh: frequency bounds in Hz
%   cwtOutput: 'abs' or 'complex' for the scalogram output type
% Outputs:
%   scalogram: [y, x, z, time, freq]
%   faxis: the CWT frequency axis [Hz] corresponding to the last dim of scalogram
function [scalogram, faxis] = scalogram_accel(volumeOverTime, sampleRate, fLow, fHigh, cwtOutput)
    sz = size(volumeOverTime);
    vs = sz(1:end - 1); % Volume size
    num_voxels = prod(vs);
    nT = sz(end);

    useGPU    = gpuDeviceCount > 0;
    chunkSize = 5000;      % voxels per batch; lower this if the GPU/RAM runs out
    
    fb = cwtfilterbank('SignalLength', nT, 'SamplingFrequency', sampleRate, 'Wavelet', 'amor', 'Boundary', 'reflection', 'FrequencyLimits', [fLow, fHigh]);
    
    SP = cwtPrepare(fb, 'single');                                      % filters pulled out once (self-checks against cwt)
    faxis = SP.faxis; num_freqs = numel(faxis);
    if useGPU, SP.psiT = gpuArray(SP.psiT); end
    
    voxelsToRun = 1:num_voxels;           % e.g. replace with find(brainMask(:)) to skip voxels outside the brain
    if cwtOutput == "complex", outCls = complex(zeros(1, 'single')); else, outCls = zeros(1, 'single'); end
    
    if iscell(volumeOverTime)
        volumeOverTime_stacked = single(reshape(volumeOverTime{3}, [num_voxels, nT])).'; % [time x voxels], time down the columns
    else
        volumeOverTime_stacked = single(reshape(volumeOverTime, [num_voxels, nT])).';
    end
    
    % Allocate the final array directly in [voxel x time x freq] order (voxels not in voxelsToRun stay 0).
    % NOTE: if the old per-voxel loop above was run, its PDI_scalogram is still in memory: this line briefly
    % needs both. Run `clearvars PDI_scalogram` first if RAM is tight (and you don't need it for comparison).
    scalogram = zeros(num_voxels, nT, num_freqs, 'like', outCls);
    
    for s = 1:chunkSize:numel(voxelsToRun)
        ii = s:min(s+chunkSize-1, numel(voxelsToRun));
        Xc = volumeOverTime_stacked(:, voxelsToRun(ii));
        if useGPU, Xc = gpuArray(Xc); end
        % cwtBatchedCore returns [time x voxel x freq]; permute just this chunk to [voxel x time x freq] and
        % write it straight into the final array, so a second full-size copy is never made
        scalogram(voxelsToRun(ii), :, :) = permute(gather(cwtBatchedCore(Xc, SP, cwtOutput)), [2 1 3]);
    end
    
    % Reshape to ny, nx, nz, nT, num_freqs (reshape is free: no copy)
    scalogram = reshape(scalogram, [vs, nT, num_freqs]);

end