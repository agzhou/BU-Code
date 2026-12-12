% Description: find the (first) time lag at which the field autocorrelation
% function's magnitude has decayed to its steady-state value

% Inputs:
%   g1: [nVoxels, nTau] complex field autocorrelation function
%   tau: [nTau, 1] time lag vector
%   absolute_tau_ss_cutoff_s: [scalar, in seconds] safe guess for when the steady state
%                           has already occurred
%   tau1_ind: [scalar] index at which tau=tau1 occurs
%   too_fast_decay_s: [scalar] if the |g1| decays before this time lag,
%                     assume the voxel is noise (not physiologically
%                     possible to have flow that fast). This should be in
%                     the same units as the tau vector.

% Outputs:
%   tau_decayed_ind: [nVoxels, 1] (first) time lag index vector where the g1 magnitude has
%                    likely finished its decay
%   voxel_quality: [nVoxels, 1] boolean value per voxel if the decay is too
%                  fast to be reasonable: true if voxel is good, false is
%                  voxel is bad.

function [tau_decayed_ind, voxel_quality] = findTauDecayed(g1, tau, tau1_ind, absolute_tau_ss_cutoff_s, too_fast_decay_s, varargin)
    if nargin > 5 % Optional input of PP, for testing
        PP = varargin{1};
    end
    
    % Check input
    if size(g1, 2) == 1
        warning('Check the g1 input: should be of size [nVoxels, nTau]')
    end
    numVoxels = size(g1, 1);

    % Crop data to consider only tau1:nTau
    tau = tau(tau1_ind:end);
    g1 = g1(:, tau1_ind:end);
    
    % Get some parameters and stuff used downstream
    nTau = length(tau); % # of time lags provided
    ag1 = abs(g1); % Get magnitude
    % ag1_smoothed = movmean(ag1, 3, 2); % Smooth the |g1| over time a little
    ag1_smoothed = ag1; % Testing - don't smooth

    % Convert cutoffs/thresholds to indices
    absolute_tau_ss_cutoff_ind = find(tau >= absolute_tau_ss_cutoff_s, 1, 'first');
    if absolute_tau_ss_cutoff_ind > nTau
        error('absolute_tau_ss_cutoff_s must be <= tau_max')
    end
    too_fast_decay_s_ind = find(tau >= too_fast_decay_s, 1, 'first');

    % First metric: when the |g1| reaches the "steady-state" value for the
    %               first time
    tau_ss = max(round(nTau*2/3), absolute_tau_ss_cutoff_ind); % A safe guess for when the g1 has approached steady state
    ag1_ss = median(ag1(:, tau_ss:end), 2); % Define the steady-state value for each voxel as the median over some tau range

    tau_decayed_ind_1 = ones(numVoxels, 1).*nTau;
    for vi = 1:numVoxels
        first_ss_ind = find(ag1_smoothed(vi, :) <= ag1_ss(vi), 1, 'first');
        if ~isempty(first_ss_ind) % Only store the index if the condition is ever met - should never need this if statement, but just in case...
            tau_decayed_ind_1(vi) = first_ss_ind;
        end
    end
    
    % Second metric: when the |g1| decays to 10% of its (initial value - steady state value) at
    %                tau = tau1
    % ag1_decay_threshold = max(0.1 .* ag1(:, 1), ones(numVoxels, 1).*0.05); % tau1 is at index 1, since it was all cropped earlier in the function
    % Threshold below which, if the g1 decays below this value before
    % too_fast_decay_s, flag it as bad.
    ag1_decay_threshold = max(ag1_ss + 0.1 .* ( ag1(:, 1) - ag1_ss ), ag1_ss + 0.05); % tau1 is at index 1, since it was all cropped earlier in the function
    tau_decayed_ind_2 = ones(numVoxels, 1);
    for vi = 1:numVoxels
        temp = find(ag1_smoothed(vi, :) <= ag1_decay_threshold(vi), 1, 'first');
        
        if ~isempty(temp) % Only store the index if the condition is ever met - should never need this if statement, but just in case...
            tau_decayed_ind_2(vi) = temp;
        % else
        %     disp(vi)
        end
    end

    % Do it separately for voxel_quality
    ag1_decay_threshold_vq = max(ag1_ss + 0.33 .* ( ag1(:, 1) - ag1_ss ), ag1_ss + 0.05); % tau1 is at index 1, since it was all cropped earlier in the function
    tau_decayed_ind_vq = ones(numVoxels, 1);
    for vi = 1:numVoxels
        temp = find(ag1_smoothed(vi, :) <= ag1_decay_threshold_vq(vi), 1, 'first');

        if ~isempty(temp) % Only store the index if the condition is ever met - should never need this if statement, but just in case...
            tau_decayed_ind_vq(vi) = temp;
            % else
            %     disp(vi)
        end
    end

    tau_decayed_ind = min(tau_decayed_ind_1, tau_decayed_ind_2); % Take the minimum of guesses #1 and #2

    % Check for bad voxels --> the decay is too fast. voxel_quality is a mask of voxels to KEEP
    voxel_quality = tau_decayed_ind_vq >= too_fast_decay_s_ind & min(ag1_smoothed(:, 1:too_fast_decay_s_ind), [], 2) > min(0.1, 0.2.*ag1_smoothed(:, 1)) & ag1_smoothed(:, 1) > 0.1;

    % Compensate for the tau cropping
    tau_decayed_ind = tau_decayed_ind + (tau1_ind - 1);
    
    % voxelTimeseriesGUI(unstackData(g1, PP), unstackData(voxel_quality, PP), 'ComplexMode', 'abs', 'Colormap', 'gray', 'Time', tau)
end