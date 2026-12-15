function [PDI, CDI, g1, noise] = IQ2g1T_2D(IQ, P, voxelRange, sv_threshold_lower, sv_threshold_upper, HPF, nTau)

    v_max_expected = 50e-3; % [m/s]
    
    % Mask the IQ to some region (according to the function input)
    zrange = voxelRange{1};
    xrange = voxelRange{2};
    IQ = IQ(zrange, xrange, :);

    % [brainMask, maskInfo] = createBrainVoxelMask(sum(abs(IQ), 4), 'MarginVoxels', 0);
    % IQ = IQ .* brainMask;   % zero out non-brain voxels before the SVD sees them
    
    % SVD decluttering
    [CM, EVs, V] = getSVs1D(IQ);
    % disp('SVs decomposed')
    if nargout > 3
        [IQf, noise] = applySVs1D_accel(IQ, CM, EVs, V, sv_threshold_lower, sv_threshold_upper);
    else
        [IQf] = applySVs1D_accel(IQ, CM, EVs, V, sv_threshold_lower, sv_threshold_upper);
    end
    % disp('SVD filtered images put together')
    clearvars CM EVs V IQ

%     figure; imagesc(squeeze(abs(IQ(:, :, :, 1)))' .^ 0.5)

    % High pass filter (apply to the post-SVD clutter filtered data)
    % HPF.dim = length(size(IQf)); % Operate on the time dimension
    % IQf_HPF = filter(HPF.b, HPF.a, IQf, [], HPF.dim);
    % clearvars IQf
    disp('Not using HPF: see IQ2g1T_2D.m')
    IQf_HPF = IQf; clearvars IQf

    % Use the IQf with separated negative and positive frequency components
    [IQf_separated, IQf_FT_separated, nFTpts] = separatePosNegFreqs(IQf_HPF); % Outputs are cell arrays in the order of: negative, positive, all frequencies
    disp("NOT using LPF")
    
    % [IQf_separated, IQf_FT_separated, ~] = separatePosNegFreqs_bandpass(IQf_HPF, v_max_expected, P.Trans.frequency*1e6, P.Resource.Parameters.speedOfSound, P.frameRate);
    % disp("LPF set with v_cutoff = " + num2str(v_max_expected*1e3) + " mm/s")

    % [PDI] = calcPowerDoppler(IQf_separated, noise);
    [PDI] = calcPowerDoppler(IQf_separated);
    [CDI] = calcColorDoppler(IQf_FT_separated, P);
    clearvars IQf_FT_separated

    % PDI = sum(abs(IQf) .^ 2, 3) ./ size(IQf, 3);
    % PDI = sum(abs(IQf) .^ 2, 3) ./ size(IQf, 3) ./ noise;
    % figure; imagesc(x_mm, z_mm, squeeze(PDI .^ 0.5)); colormap hot; colorbar; title('Power Doppler'); xlabel('x [mm]'); ylabel('z [mm]')
    % figure; imagesc(x_mm, z_mm, squeeze(abs(IQ(:, :, 1)))); colorbar; title('IQ'); xlabel('x [mm]'); ylabel('z [mm]')

    % Calculate g1
    % Store g1 for each frequency component in a cell array
    g1 = cell(size(IQf_separated));
    
    for j = 1:length(g1)
        g1{j} = g1T_fft(IQf_separated{j}, nTau); % Use the base filtered IQ
        % g1{j} = g1T_fft(IQf_separated_masked{j}, nTau); % Use the filtered IQ with system noise removed
    end
end