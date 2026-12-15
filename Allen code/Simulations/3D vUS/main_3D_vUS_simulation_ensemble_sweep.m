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

%% Define Simulation Parameter struct
% v_gp = [5, 10, 15].*1e-3; % [m/s] VELOCITIES TO SWEEP OVER
v_gp = [10].*1e-3; % [m/s] VELOCITIES TO SWEEP OVER

numRepeats = 10;

% SP.endDepthMM = 1; % End depth [mm]
% SP.startDepthMM = 0; % Start depth [mm]
SP.c = 1540; % Speed of sound [m/s]
SP.f = 15.625 * 1e6; % Ultrasound frequency [Hz]
SP.wl = SP.c / SP.f; % Wavelength [m]
SP.frameRate = 2000; % Frame rate [Hz]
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

% SP.snr = 50; % Choose the SNR for the data vs. Gaussian white noise (5 is what Bingxue used)
SP.snr = 100000;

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
SP.window = 4; % Window to simulate over [s]
SP.numFrames = SP.window * SP.frameRate;
% SP.numFrames = 50;
% SP.numFrames = 500;

%% Loop over numRepeats - test different ensembles
for n = 1:numRepeats
    rng('shuffle')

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
    % sIQ_SG = awgn(sIQ_SG, SP.snr, 'measured', 'db');
    % sIQ_RCA = awgn(sIQ_RCA, SP.snr, 'measured', 'db');
    
    %% Calculate g1 (data should be zero meaned already!!)
    nTau = round(50e-3 * SP.frameRate); % Number of time lags to calculate g1 at
    g1_SG = sim_g1T(sIQ_SG.', nTau).';
    g1_RCA = sim_g1T(sIQ_RCA.', nTau).';
    % voxel.g1_SG = g1T_fft(voxel.sIQ_SG, nTau);
    % voxel.g1_RCA = g1T_fft(voxel.sIQ_RCA, nTau);

    % Plot for testing
    % tau = 0:1/SP.frameRate:(SP.numFrames-1)/SP.frameRate;
    tau = 0:1/SP.frameRate:(nTau-1)/SP.frameRate;
    
    plot_g1(sIQ_SG, g1_SG, tau.*1e3, 'ms', v_gp.*1e3, "mm/s")
    plot_g1(sIQ_RCA, g1_RCA, tau.*1e3, 'ms', v_gp.*1e3, "mm/s")
end
%

% % plotPoints(new_cyl_vessel, SP)
% figure; plot(tau, real(voxel.sIQ - mean(voxel.sIQ))); title('real[sIQ - mean(sIQ)]')
% % figure; plot(tau, imag(voxel.sIQ - mean(voxel.sIQ)))
% 
% % voxel.g1 = sim_g1T(voxel.sIQ - mean(voxel.sIQ));
% figure; plot(tau .* 1e3, abs(voxel.g1)); xlabel('tau [ms]'); ylabel("|g_1|")
% figure; plot(real(voxel.g1), imag(voxel.g1), '-o'); axis square; title('Complex g1') 
% % figure; scatter3(voxel.data(:, 1), voxel.data(:, 2), voxel.data(:, 3), '.'); axis square

% 
% %% FFT to visualize the flow speed's effect
% fD = -2 * SP.f * (SP.flow_v_mm_s/1e3)/SP.c;
% F = fftshift(fft(voxel.sIQ));
% f = linspace(-SP.frameRate/2, SP.frameRate/2, length(F));
% figure; plot(f, abs(F), 'LineWidth', 2); xlabel('f [Hz]'); hold on
% xline(abs(fD), 'r-', 'LineWidth', 2)
% hold off
% % ylabel("|F(sIQ)|")
% ylabel("Amplitude")
% title("Fourier spectrum of simulated sIQ for v = " + num2str(SP.flow_v_mm_s) + " mm/s")
% fontsize(20, 'points')
% legend("Fourier spectrum of sIQ", "Predicted Doppler frequency for v = " + num2str(SP.flow_v_mm_s) + " mm/s --> f_D = " + num2str(abs(fD)) + " Hz", 'Location', 'northwest')
% 
% %% Nonlinear Least Squares fitting of |g1T|
% 
% % Define a maximum tau to fit to (improve accuracy)
% tau_max = 40 / 1e3; % [s]
% tau_mask = tau < tau_max;
% tau_range = tau(tau_mask);
% 
% % Define a function handle for |g1T|
% % Let x = [Ns, vx, vy, vz]
% Rs = SP.scatterReflectivity;
% % Rs = mean(voxel.data(:, 4)); % Average reflection coefficient of scatterer
% % Re = SP.snr; % "Noise level of imaging system"
% Re = 0 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % Re = 1e-8
% abs_g1T_model = @(x, tau) x(1)*Rs*(pi^1.5)*SP.sigma(1)*SP.sigma(2)*SP.sigma(3) ...
%                           / ( x(1)*Rs*(pi^1.5)*SP.sigma(1)*SP.sigma(2)*SP.sigma(3) + Re ) ...
%                           .* exp( -(x(2) .* tau).^2./(4.*SP.sigma(1)^2) -(x(3) .* tau).^2./(4.*SP.sigma(2)^2) -( (x(4) .* tau).^2) ./(4.*SP.sigma(3)^2) );
% 
% 
% % Fit the unknown parameters (x) with the simulation and compare to the ground truth
% % TESTING: INITIAL GUESS AND UPPER/LOWER BOUNDS
% testx = [size(voxel.data, 1), 0, 0, SP.flow_v_mm_s/1e3];
% x0 = testx %%%%%%%% testing
% lb = [0, 0, 0, -1000] .* 1e-3
% ub = [Inf, 0, 0, 1000] .* 1e-3
% % x_fit = lsqcurvefit(abs_g1T_model, x0, tau, abs(voxel.g1))
% % x_fit = lsqcurvefit(abs_g1T_model, x0, tau, abs(voxel.g1), lb, ub)
% x_fit = lsqcurvefit(abs_g1T_model, x0, tau_range, abs(voxel.g1(tau_mask)), lb, ub)
% 
% %% Input the ground truth parameters to see what the |g1T| model looks like
% lw = 2; % line width
% test_abs_g1T_model = abs_g1T_model(testx, tau_range);
% figure; plot(tau_range*1e3, test_abs_g1T_model, 'LineWidth', lw); xlabel('tau [ms]'); ylabel("|g_1|")
% hold on; plot(tau_range .* 1e3, abs(voxel.g1(tau_mask)), 'LineWidth', lw);
% 
% % Plot the fit
% abs_g1T_fit = abs_g1T_model(x_fit, tau_range);
% plot(tau_range .* 1e3, abs_g1T_fit, 'LineWidth', lw);
% % test2 = abs_g1T_model([7849, 0, 0, .0445], tau);
% % test2 = abs_g1T_model([7849, 0, 0, .0845], tau);
% % plot(tau .* 1e3, test2);
% hold off
% legend("Ground truth |g_1| model: v = " + num2str(SP.flow_v_mm_s) + " mm/s", "|g_1| simulation", "Nonlinear fit on simulated |g_1|: v = " + num2str(x_fit(4) * 1e3) + " mm/s")
% title("|g_1| model, simulation, and fit: v = " + num2str(SP.flow_v_mm_s) + " mm/s")
% fontsize(20, 'points')
% %%
% 
% % %% Nonlinear Least Squares fitting of FULL g1T
% % % Define a function handle for g1T
% % % Let x = [Ns, vx, vy, vz]
% % Rs = SP.scatterReflectivity;
% % % Rs = mean(voxel.data(:, 4)); % Average reflection coefficient of scatterer
% % % Re = SP.snr; % "Noise level of imaging system"
% % Re = 0 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % % Re = 1e-8
% % k = 2*pi/SP.wl;
% % g1T_model = @(x, tau) x(1)*Rs*(pi^1.5)*SP.sigma(1)*SP.sigma(2)*SP.sigma(3) ...
% %                           / ( x(1)*Rs*(pi^1.5)*SP.sigma(1)*SP.sigma(2)*SP.sigma(3) + Re ) ...
% %                           .* exp( -(x(2) .* tau).^2./(4.*SP.sigma(1)^2) -(x(3) .* tau).^2./(4.*SP.sigma(2)^2) -(x(4) .* tau).^2./(4.*SP.sigma(3)^2) ...
% %                           .* exp( 2.*1i.*(k).*x(4).*tau ));
% % 
% % 
% % % Fit the unknown parameters (x) with the simulation and compare to the ground truth
% % x0 = testx %%%%%%%% testing
% % x_fit = lsqcurvefit(g1T_model, x0, tau, voxel.g1)
% % 
% % %% Input the ground truth parameters to see what the g1T model looks like
% % testx = [size(voxel.data, 1), 0, 0, SP.flow_v_mm_s/1e3];
% % test_abs_g1T_model = g1T_model(testx, tau);
% % figure; plot(tau*1e3, test_abs_g1T_model); xlabel('tau [ms]'); ylabel("|g_1|")
% % hold on; plot(tau .* 1e3, abs(voxel.g1));
% % legend("g_1 model with ground truth parameters", "g_1 simulation")
% % % Plot the fit
% % abs_g1T_fit = g1T_model(x_fit, tau);
% % plot(tau .* 1e3, abs_g1T_fit);
% % % test2 = abs_g1T_model([7849, 0, 0, .0445], tau);
% % test2 = g1T_model([7849, 0, 0, .0845], tau);
% % plot(tau .* 1e3, test2);
% % hold off
