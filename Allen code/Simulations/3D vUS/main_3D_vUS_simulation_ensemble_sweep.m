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

% numRepeats = 1;
numRepeats = 10;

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
% % Initialize fit result matrices. # ensembles x # parameters
% SG.x = zeros(numRepeats, 6);
% RCA.x = zeros(numRepeats, 7);
% 
% tau_mask = 2:length(tau);
% 
% for n = 1:numRepeats
%     g1_SG_exp = g1_SG(:, n);
%     g1_RCA_exp = g1_RCA(:, n);
%     g1_SG_exp_split = [real(g1_SG_exp), imag(g1_SG_exp)];
%     g1_RCA_exp_split = [real(g1_RCA_exp), imag(g1_RCA_exp)];
% 
%     SG.fun = @(x) vUS_3D_num_wrapper(x, tau(tau_mask), k0, sigma_SG, true) - g1_SG_exp_split(tau_mask, :);
%     RCA.fun = @(x) vUS_3D_num_RCA_vec(x, tau(tau_mask), k0, sigma_RCA, true) - g1_RCA_exp_split(tau_mask, :);
% 
%     % Normal fitting bounds
%     SG.lb = [0, -50e-3, 0, 0, 2, 0];
%     SG.ub = [50e-3, 50e-3, 1, 1, 3, 1];
%     SG.x0 = [0.0001, 0.0001, 1, 0, 2.5, 1]; % v_tgp0, v_zgp0, F, DC, k, a guesses [m/s]
% 
%     RCA.lb = [0, 0, -50e-3, 0, 0, 2, 0];
%     RCA.ub = [50e-3, 50e-3, 50e-3, 1, 1, 3, 1];
%     RCA.x0 = [0.0001, 0.0002, 0.0001, 1, 0, 2.5, 1]; % v_xgp0, v_ygp0, v_zgp0, F, DC, k, a guesses [m/s]
% 
%     opts = optimoptions('lsqnonlin', 'Display', 'off', 'SpecifyObjectiveGradient', false);
%     SG.x(n, :) = lsqnonlin(SG.fun, SG.x0, SG.lb, SG.ub, opts);
%     RCA.x(n, :) = lsqnonlin(RCA.fun, RCA.x0, RCA.lb, RCA.ub, opts);
%     % g1_fit{ki} = vUS_2D_num_wrapper(x_fit{ki}, tau, k0, sigma, false);
% 
%     SG.g1_fit(n, :) = vUS_3D_num_wrapper(SG.x(n, :), tau(tau_mask), k0, sigma_SG, false);
%     RCA.g1_fit(n, :) = vUS_3D_num_RCA_vec(RCA.x(n, :), tau(tau_mask), k0, sigma_RCA, false);
% 
% end
% 
% figure; plot(g1_RCA)
% hold on; plot(RCA.g1_fit); hold off
% 
% figure; plot(tau, abs(g1_RCA), tau, abs(RCA.g1_fit))

%% Fit each ensemble's g1 and see how much spread exists in the estimated speeds (accelerated quadrature models)
% Same as the section above, but with the fixed-quadrature models and Levenberg-Marquardt solvers used in
% main_vUS_3D_LE.m. All ensembles are fit in one call per PSF model. Results go into SG_quad and RCA_quad,
% so they don't overwrite the integral()/lsqnonlin results from the section above.

% Solver:
%   'batched': fitBatchedLM.m
%   'mex':     fitVusMex.m, compiled multithreaded CPU solver. Run build_vus_fit_mex once first (needs a C++
%              compiler and an AVX-512 CPU). Uses lmTol, but not useGPU, chunkSize or lmPrecision, and
%              evaluates the SG and RCA models in single precision
% quadFitter = 'batched';
quadFitter = 'mex';
addpath(fileparts(which('fitBatchedLM'))) % vUS folder
addpath(fileparts(fileparts(which('fitBatchedLM')))) % Processing folder, for calcR2.m
if ~any(strcmp(quadFitter, {'batched', 'mex'}))
    error('quadFitter must be ''batched'' or ''mex''.')
elseif strcmp(quadFitter, 'mex') && exist('vus_fit_mex', 'file') ~= 3
    error('vus_fit_mex is not compiled. Run build_vus_fit_mex once, or set quadFitter = ''batched''.')
end

useGPU = false; % Only worth it for a very large numRepeats
chunkSize = 4096; % Ensembles per batch
lmPrecision = 'double'; % 'single' or 'double'
lmTol = 1e-10; % Convergence tolerance (relative cost change; the step tolerance is 10x this)

t1i = 2; % Index of the first lag to fit (2 skips tau = 0, as in main_vUS_3D_LE.m)
[s, w] = gaussLegendre01(48);

% Experimental g1, stacked as [# ensembles, nTau] (non-conjugate transpose)
g1_SG_stacked = g1_SG.';
g1_RCA_stacked = g1_RCA.';

% Axial component initial guess from the phase of each ensemble's g1
PP = struct('frameRate', SP.frameRate, 'k0', k0);
Vz0_SG = findVzPhaseDiff(g1_SG_stacked, PP);
Vz0_RCA = findVzPhaseDiff(g1_RCA_stacked, PP);
Vt0 = 5e-3; % Initial transverse velocity guess [m/s]
o = ones(numRepeats, 1);

fitOpts = struct('window', [], 't1i', t1i, 'jacobian', 'analytic', 'xscale', [], 'useGPU', useGPU, ...
    'precision', lmPrecision, 'tol', lmTol, 'chunkSize', chunkSize);

% -- Single-Gaussian PSF model: [v_tgp, v_zgp, F, DC, k, a] -- %
tic
SG_quad = struct();
SG_quad.lb = [0, -50e-3, 0, 0, 2, 0];
SG_quad.ub = [50e-3, 50e-3, 1, 1, 3, 1];
SG_quad.x0 = [Vt0.*o, Vz0_SG, o, 0.*o, 2.5.*o, 0.7.*o];
SG_quad.opts = fitOpts;
SG_quad.opts.xscale = [1e-2 1e-2 1 1 1 1];
SG_quad.model = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), k0, sigma_SG, s, w);
if strcmp(quadFitter, 'mex')
    [SG_quad.x, SG_quad.cost, ~, SG_quad.conv] = fitVusMex('SG', SG_quad.x0, g1_SG_stacked, SG_quad.lb, SG_quad.ub, SG_quad.opts, tau, k0, sigma_SG, s, w);
else
    [SG_quad.x, SG_quad.cost, ~, SG_quad.conv] = fitBatchedLM(SG_quad.model, SG_quad.x0, g1_SG_stacked, SG_quad.lb, SG_quad.ub, SG_quad.opts);
end
SG_quad.v = sqrt(SG_quad.x(:, 1).^2 + SG_quad.x(:, 2).^2);
SG_quad.g1_fit = SG_quad.model(SG_quad.x.', 1:nTau).'; % [# ensembles, nTau]
SG_quad.R2 = calcR2(SG_quad.g1_fit(:, t1i:end), g1_SG_stacked(:, t1i:end), 2);
toc

% -- RCA-specific PSF model: [v_xgp, v_ygp, v_zgp, F, DC, k, a] -- %
tic
RCA_quad = struct();
RCA_quad.lb = [0, 0, -50e-3, 0, 0, 2, 0];
RCA_quad.ub = [50e-3, 50e-3, 50e-3, 1, 1, 3, 1];
RCA_quad.x0 = [Vt0.*o, 0.5.*Vt0.*o, Vz0_RCA, o, 0.*o, 2.5.*o, 0.7.*o]; % Avoid a symmetric start for v_xgp, v_ygp
RCA_quad.opts = fitOpts;
RCA_quad.opts.xscale = [1e-2 1e-2 1e-2 1 1 1 1];
RCA_quad.model = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), k0, sigma_RCA, s, w);
if strcmp(quadFitter, 'mex')
    [RCA_quad.x, RCA_quad.cost, ~, RCA_quad.conv] = fitVusMex('RCA', RCA_quad.x0, g1_RCA_stacked, RCA_quad.lb, RCA_quad.ub, RCA_quad.opts, tau, k0, sigma_RCA, s, w);
else
    [RCA_quad.x, RCA_quad.cost, ~, RCA_quad.conv] = fitBatchedLM(RCA_quad.model, RCA_quad.x0, g1_RCA_stacked, RCA_quad.lb, RCA_quad.ub, RCA_quad.opts);
end
RCA_quad.v = sqrt(sum(RCA_quad.x(:, 1:3).^2, 2));
RCA_quad.g1_fit = RCA_quad.model(RCA_quad.x.', 1:nTau).'; % [# ensembles, nTau]
RCA_quad.R2 = calcR2(RCA_quad.g1_fit(:, t1i:end), g1_RCA_stacked(:, t1i:end), 2);
toc

% Spread of the estimated speeds across ensembles
fprintf('SG  (%s): v = %.2f +/- %.2f mm/s (mean +/- SD, n = %d), median R2 = %.3f, %d/%d converged\n', ...
    quadFitter, mean(SG_quad.v)*1e3, std(SG_quad.v)*1e3, numRepeats, median(SG_quad.R2), nnz(SG_quad.conv), numRepeats)
fprintf('RCA (%s): v = %.2f +/- %.2f mm/s (mean +/- SD, n = %d), median R2 = %.3f, %d/%d converged\n', ...
    quadFitter, mean(RCA_quad.v)*1e3, std(RCA_quad.v)*1e3, numRepeats, median(RCA_quad.R2), nnz(RCA_quad.conv), numRepeats)

figure; plot(g1_RCA)
hold on; plot(RCA_quad.g1_fit.'); hold off

figure; plot(tau, abs(g1_RCA), tau, abs(RCA_quad.g1_fit))

clearvars g1_SG_stacked g1_RCA_stacked Vz0_SG Vz0_RCA o fitOpts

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