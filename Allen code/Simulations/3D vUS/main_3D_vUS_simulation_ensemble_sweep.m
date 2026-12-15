%% TO DO:
%   - Update scatterer density
%   - Add velocity distribution options (and change v to v_gp)

clearvars

%% Add the Simulations folder to path
codeDir = cd;
codeDir_split = split(string(codeDir), filesep);
simCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "BU-Code"))), '\') + "\Allen Code\Simulations\");
addpath(genpath(simCodePath))
speckleTrackingCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "BU-Code"))), '\') + "\Allen Code\Processing\Speckle tracking\");
addpath(genpath(speckleTrackingCodePath))
vUSCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "BU-Code"))), '\') + "\Allen Code\Processing\vUS\");
addpath(genpath(vUSCodePath))

%% Define Simulation Parameter struct
% v_gp = [5, 10, 15].*1e-3; % [m/s] VELOCITIES TO SWEEP OVER
v_gp = [10].*1e-3; % [m/s] VELOCITIES TO SWEEP OVER

numRepeats = 1;
% numRepeats = 10;

% SP.endDepthMM = 1; % End depth [mm]
% SP.startDepthMM = 0; % Start depth [mm]
SP.c = 1540; % Speed of sound [m/s]
SP.f = 15.625 * 1e6; % Ultrasound frequency [Hz]
SP.wl = SP.c / SP.f; % Wavelength [m]
SP.frameRate = 2000; % Frame rate [Hz]
SP.lambda0 = SP.c./SP.f; % m
k0 = 2*pi/SP.lambda0; % m^-1
% SP.frameRate = 10000; % Frame rate [Hz]
% vesselX = 100e-6;    % x dimension
% vesselY = 100e-6;    % y dimension
% vesselZ = endDepthMM/1e3;  % z dimension
SP.scatterReflectivity = 1.0;
SP.dim = 3; % Base vessel is defined to run along z

% Flow profile parameters
% a = 0
a = 0.7
% a = 1
k = 2

% Field-based sigmas from the complex PSF measured decorrelation
% For: 5 angles from -5 to 5 deg, 15.625 MHz, Verasonics sim
sigma_SG = [77.869, 77.869, 40.617].*1e-6;
sigma_RCA = [32.431, 211.06, 40.617].*1e-6;

SP.snr = 5; % Choose the SNR for the data vs. Gaussian white noise (5 is what Bingxue used)
% SP.snr = 100000;

% SP.vesselDiam = 50e-6; % Vessel diameter [m]
SP.vesselDiam = 30e-6; % Vessel diameter [m]

% SP.vesselLength = (SP.endDepthMM - SP.startDepthMM)/1e3;  % Vessel length [m]
SP.vesselLength = 2 * 1e-3;  % Vessel length [m]

% Define the center of the vessel  
% SP.xstart = 0;
% SP.ystart = 0;
% SP.zstart = 0;
SP.vesselCenter = [0, 0, 0]; % [x, y, z]

% -- Define vessel rotation angles -- %
% Start with the vessel axis aligned with the z axis. Define the polar
% angle 'theta' as the vessel's angle from the z axis, and the azimuthal 
% angle 'phi' as the angle of the vessel's projection onto the xy plane
% from the x axis (https://en.wikipedia.org/wiki/Spherical_coordinate_system)
theta = 45;
phi = 15;
% theta = 0;
% phi = 0;
% For simplicity, treat these as first a -rotation about x and then a
% rotation about z
SP.vesselAngle = [-theta, 0, phi]; % (x, y, z) [deg]

% SP.flow_v_mm_s = 15;
% SP.flow_v_mm_s = 10;
% SP.flow_v_mm_s = 125;
% SP.flow_v_mm_s = 1250;
SP.flow_dim = 3; %%%%%%%%

% Define time steps
SP.window = 0.5; % Window to simulate over [s]
% SP.window = 20; % Window to simulate over [s]
SP.numFrames = SP.window * SP.frameRate;
% SP.numFrames = 50;
% SP.numFrames = 500;

% Time lags
nTau = round(50e-3 * SP.frameRate); % Number of time lags to calculate g1 at
% tau = 0:1/SP.frameRate:(SP.numFrames-1)/SP.frameRate;
tau = (0:1/SP.frameRate:(nTau-1)/SP.frameRate).';

%% Loop over numRepeats - test different ensembles
% Initialize variables to store the simulation results (across repeats)
sIQ_SG = zeros(SP.numFrames, numRepeats);
sIQ_RCA = zeros(SP.numFrames, numRepeats);
g1_SG = zeros(nTau, numRepeats);
g1_RCA = zeros(nTau, numRepeats);

for n = 1:numRepeats
    rng('shuffle') % Change rng seed every repeat --> new ensemble

    % Do the simulation for this ensemble
    [sIQ_SG_temp, sIQ_RCA_temp, g1_SG_temp, g1_RCA_temp] = simulateFlow(SP, v_gp, k, a, sigma_SG, sigma_RCA, nTau);
    
    % Store the results
    sIQ_SG(:, n) = sIQ_SG_temp;
    sIQ_RCA(:, n) = sIQ_RCA_temp;
    g1_SG(:, n) = g1_SG_temp;
    g1_RCA(:, n) = g1_RCA_temp;

    
end
plot_g1(sIQ_SG, g1_SG, tau.*1e3, 'ms', v_gp.*1e3, "mm/s")
plot_g1(sIQ_RCA, g1_RCA, tau.*1e3, 'ms', v_gp.*1e3, "mm/s")

%% Fit each ensemble's g1 and see how much spread exists in the estimated speeds
% Initialize fit result matrices. # ensembles x # parameters
SG.x = zeros(numRepeats, 6);
RCA.x = zeros(numRepeats, 7);

tau_mask = 1:length(tau);

for n = 1:numRepeats
    g1_SG_exp = g1_SG(:, n);
    g1_RCA_exp = g1_RCA(:, n);
    g1_SG_exp_split = [real(g1_SG_exp), imag(g1_SG_exp)];
    g1_RCA_exp_split = [real(g1_RCA_exp), imag(g1_RCA_exp)];

    SG.fun = @(x) vUS_3D_num_wrapper(x, tau(tau_mask), k0, sigma_SG, true) - g1_SG_exp_split(tau_mask, :);
    RCA.fun = @(x) vUS_3D_num_RCA_vec(x, tau(tau_mask), k0, sigma_RCA, true) - g1_RCA_exp_split(tau_mask, :);

    % Normal fitting bounds
    SG.lb = [0, -50e-3, 0, 0, 2, 0];
    SG.ub = [50e-3, 50e-3, 1, 1, 3, 1];
    SG.x0 = [0.0001, 0.0001, 1, 0, 2.5, 1]; % v_tgp0, v_zgp0, F, DC, k, a guesses [m/s]

    RCA.lb = [0, 0, -50e-3, 0, 0, 2, 0];
    RCA.ub = [50e-3, 50e-3, 50e-3, 1, 1, 3, 1];
    RCA.x0 = [0.0001, 0.0002, 0.0001, 1, 0, 2.5, 1]; % v_xgp0, v_ygp0, v_zgp0, F, DC, k, a guesses [m/s]

    opts = optimoptions('lsqnonlin', 'Display', 'off', 'SpecifyObjectiveGradient', false);
    SG.x(n, :) = lsqnonlin(SG.fun, SG.x0, SG.lb, SG.ub, opts);
    RCA.x(n, :) = lsqnonlin(RCA.fun, RCA.x0, RCA.lb, RCA.ub, opts);
    % g1_fit{ki} = vUS_2D_num_wrapper(x_fit{ki}, tau, k0, sigma, false);

    SG.g1_fit(n, :) = vUS_3D_num_wrapper(SG.x(n, :), tau(tau_mask), k0, sigma_SG, false);
    RCA.g1_fit(n, :) = vUS_3D_num_RCA_vec(RCA.x(n, :), tau(tau_mask), k0, sigma_RCA, false);

end

figure; plot(g1_RCA)
hold on; plot(RCA.g1_fit); hold off

figure; plot(tau, abs(g1_RCA), tau, abs(RCA.g1_fit))

%% Helper functions
function [sIQ_SG, sIQ_RCA, g1_SG, g1_RCA] = simulateFlow(SP, v_gp, k, a, sigma_SG, sigma_RCA, nTau)
    % Define a voxel
    voxel.center = [0, 0, 0]; % Center coords of the voxel
    voxel.size = [100e-6, 100e-6, 100e-6]; % Define x, y, z dimensions of the voxel
    % voxel.size = [100e-6, 100e-6, 100e-6] .* 2; % Define x, y, z dimensions of the voxel
    % voxel.size = [500e-6, 500e-6, 500e-6]; % Define x, y, z dimensions of the voxel
    % voxel.size = [1000e-6, 1000e-6, 1000e-6]; % Define x, y, z dimensions of the voxel

    % Get points in a cylindrical "vessel"
    % [cyl_vessel, SP] = genRandomPts3D_cyl(SP);
    [cyl_vessel] = genRandomPts3D_cyl(SP);
    % plotPoints(cyl_vessel, SP)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Define a rotation matrix for final manipulation %
    cyl_vessel_rot = rotateVessel(cyl_vessel, SP.vesselAngle, SP);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Define sIQ variables. Dimensions are (# frames, # of velocities to sweep over).
    sIQ_SG = zeros(SP.numFrames, length(v_gp));
    sIQ_RCA = zeros(SP.numFrames, length(v_gp));
    
    % Get all the data within the voxel at frame 1
    voxel.data = getDataInVoxel(cyl_vessel, voxel); % Note: voxel.data for now is just a container that is always changing
    for vi = 1:length(v_gp)
        sIQ_SG(1, vi) = voxel_sIQ_models(voxel, sigma_SG, 'SG', SP);
        sIQ_RCA(1, vi) = voxel_sIQ_models(voxel, sigma_RCA, 'RCA', SP);
    end
    
    % Create anonymous function for the used flow profile
    flowProfiles = cell(length(v_gp), 1);
    for vi = 1:length(v_gp)
        flowProfiles{vi} = @(pts) tangelderFlowProfile(pts, v_gp(vi), SP.frameRate, k, a, SP.dim, SP.vesselDiam, SP.vesselCenter);
    end
    
    new_cyl_vessels = cell(length(v_gp), 1);
    for vi = 1:length(v_gp)
        % [new_cyl_vessel, SP] = movePoints(cyl_vessel, SP);
        [new_cyl_vessels{vi}, ~] = movePoints_flowProfiles(cyl_vessel, flowProfiles{vi}, SP);
    end
    % plotPoints(new_cyl_vessel, SP)
    
    % Go through each frame, moving the points, and update the voxel data/sIQ
    tic
    for fi = 2:SP.numFrames
        for vi = 1:length(v_gp)
            new_cyl_vessel_rot = rotateVessel(new_cyl_vessels{vi}, SP.vesselAngle, SP);
            voxel.data = getDataInVoxel(new_cyl_vessel_rot, voxel);
            sIQ_SG(fi, vi) = voxel_sIQ_models(voxel, sigma_SG, 'SG', SP);
            sIQ_RCA(fi, vi) = voxel_sIQ_models(voxel, sigma_RCA, 'RCA', SP);
            % voxel.sIQ(fi) = voxel_sIQ(voxel, SP);
            % % temp_sIQ = voxel_sIQ(voxel, SP);
            % % voxel.sIQ(fi) = temp_sIQ - mean(temp_sIQ);
            % % voxel.sIQ(fi) = temp_sIQ;
        
            % plotPoints(voxel.data, SP)
            % plotPoints(new_cyl_vessel, SP)
        
            % Move and update points
            % % [new_cyl_vessel, SP] = movePoints(new_cyl_vessel, SP);
            % [new_cyl_vessel, SP] = movePoints_flowProfiles(new_cyl_vessel, flowProfile, SP);
        
            % [new_cyl_vessel, SP] = movePoints(cyl_vessel, SP);
            [new_cyl_vessels{vi}, ~] = movePoints_flowProfiles(new_cyl_vessels{vi}, flowProfiles{vi}, SP);
        end
    end
    
    toc
    clearvars fi vi
    
    % ZERO MEAN THE sIQ
    sIQ_SG = sIQ_SG - mean(sIQ_SG, 1);
    sIQ_RCA = sIQ_RCA - mean(sIQ_RCA, 1);
    
    % Add white Gaussian noise
    sIQ_SG = awgn(sIQ_SG, SP.snr, 'measured', 'db');
    sIQ_RCA = awgn(sIQ_RCA, SP.snr, 'measured', 'db');
    
    %% Calculate g1 (data should be zero meaned already!!)
    nTau = round(50e-3 * SP.frameRate); % Number of time lags to calculate g1 at
    g1_SG = sim_g1T(sIQ_SG.', nTau).';
    g1_RCA = sim_g1T(sIQ_RCA.', nTau).';
    % voxel.g1_SG = g1T_fft(voxel.sIQ_SG, nTau);
    % voxel.g1_RCA = g1T_fft(voxel.sIQ_RCA, nTau);

    % tau = 0:1/SP.frameRate:(SP.numFrames-1)/SP.frameRate;
    tau = 0:1/SP.frameRate:(nTau-1)/SP.frameRate;
end