%% Description:
%   Calculate flow velocity from volumetric fUS data using the vUS method
%   (Tang et al., 2020)

%% Only use if needed: convert Jianbo/Bingxue's acquisition parameters to something I can use
% First: manually load an IQ file, like: load('E:\PROJ_tlfUS\IQdata\0806_2021_BL3_vUS_run1(good)\IQ-10-5-5000-1000-1-BL3-1.mat')
% if ~exist('P_old', 'var')
%     P_old = P; clearvars P
% end
% [P] = oldP2P(P_old);

%% Add the Processing folder to path
codeDir = cd;
codeDir_split = split(string(codeDir), filesep);
% AllenVerasonicsCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "Allen code"))), '\') + "\Verasonics");
AllenProcessingCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "BU-Code"))), '\') + "\Allen Code\Processing\");
addpath(genpath(AllenProcessingCodePath))
% ErrorFunctionCodePath = fullfile(join(codeDir_split(1:find(contains(codeDir_split, "BU-Code"))), '\') + "\Allen Code\ErrorFunction\");
% addpath(genpath(ErrorFunctionCodePath))

%% Load data and things
if ~exist('PDpath', 'var')
    PDpath = uigetdir('D:\Allen\Data\', 'Select the Processed Data path');
    PDpath = [PDpath, '\'];
end

% Load acquisition parameters: params.mat
if ~exist('P', 'var')
    % Choose and load the params.mat file (from the acquisition)
    [params_filename, params_pathname, ~] = uigetfile('*.mat', 'Select the params file', [PDpath, '..\params.mat']);
    load([params_pathname, params_filename])
end
clearvars params_filename params_pathname

% Choose and load the processing parameters: fUS_proc_params.mat file (from IQ2g1T_3D_loop.m)
[proc_params_filename, proc_params_pathname, ~] = uigetfile('*.mat', 'Select the processing params file', [PDpath, '\fUS_proc_params.mat']);
load([proc_params_pathname, proc_params_filename])
clearvars proc_params_filename proc_params_pathname

%% Check the frame rate - hardware could lag behind the nominal one
if ~exist('RFtimeTags', 'var')
    frameRate = checkFrameRate(P, [PDpath, '..']);
end
% Load RF time tags: RFtimeTags.mat
% if ~exist('RFtimeTags', 'var')
%     % Choose and load the RFTimeTagsPerChannel.mat file (from the acquisition and running readRFTimeTags.m)
%     [RFTT_filename, RFTT_pathname, ~] = uigetfile('*.mat', 'Select the RF timetags file', [PDpath, '..\RFTimeTagsPerChannel.mat']);
%     load([RFTT_pathname, RFTT_filename])
% end
% 
% dt_all = diff(squeeze(mean(RFTimeTags_allSFStacked, 1)), 1); % Difference in frame timetags
% dt_subframe = dt_all(dt_all < 0.8*(1/P.sfRate - P.numFramesPerBuffer/P.frameRate)); % Remove the large inter-superframe jumps
% dt = mean(dt_subframe);
% frameRate_actual = 1/dt; % Actual frame rate
% 
% % Set the downstream-used frameRate to the actual frame rate
% if abs(P.frameRate - frameRate_actual) > 10
%     warning("Nominal frame rate (" + num2str(P.frameRate) + " Hz) was not supported by the hardware during data acquisition. Using the actual frame rate of " + num2str(frameRate_actual) + " Hz instead.")
%     frameRate = frameRate_actual;
% else
%     frameRate = P.frameRate;
% end

%% (Only if using continuous data) load some chunk of continuous superframes
% IQfilenameStructure = ['IQ-', num2str(P.maxAngle), '-', num2str(P.na), '-', num2str(P.frameRate), '-', num2str(P.numFramesPerBuffer), '-1-'];
% 
% startFile = 1; endFile = 1;
% nsfpe = (endFile - startFile + 1)*P.numFramesPerBuffer;% Number of superframes per ensemble
% load([IQpath, IQfilenameStructure, num2str(startFile)])
% IQle = []; % long ensemble IQ
% 
% for fi = startFile:endFile
%     load([IQpath, IQfilenameStructure, num2str(fi)])
%     IQle = cat(3, IQle, IQ);
% end
% 
% IQ = IQle; clearvars IQle



%% Define some parameters

% Define the sigma values, from simulations
%   Single-Gaussian version
% % sigma_SG = [121.8936, 121.8936, 44.3846].*1e-6; % Field-based sigma values (x, y, z) [m] for the RC15gV probe at 13.6 MHz and 11 x 2 angles from -5 to 5 deg (G:\My Drive\Data\RC15gV PSF sim - 11 angles from -5 to 5 deg)
% % sigma_SG = [151.5410, 151.5410, 44.6252].*1e-6; % Field-based sigma values (x, y, z) [m] for the RC15gV probe at 13.6 MHz and 11 x 2 angles from -6 to 6 deg
% % sigma_SG = [130.1474, 130.1474, 44.7070].*1e-6; % Field-based sigma values (x, y, z) [m] for the RC15gV probe at 13.6 MHz and 5 x 2 angles from -6 to 6 deg

% sigma_SG = [73.249, 73.249, 36.473].*1e-6; % same but from the complex PSF measured decorrelation fit
% disp('5 angles from -6 to 6 deg')

% sigma_SG = [77.869, 77.869, 40.617].*1e-6; % from the complex PSF measured decorrelation fit
% disp('5 angles from -5 to 5 deg')

% sigma_SG = [89.444, 89.444, 40.432].*1e-6;
% disp('5 angles from -0.9626 to 0.9626 deg')

sigma_SG = [95.39, 95.39, 40.53].*1e-6; % from the complex PSF measured decorrelation fit
disp('9 x 2 angles from -4 to 4 deg')

%   RCA-specific orthogonal Gaussians version
% sigma_RCA = [57.6, 286.5, 50.1].*1e-6; % Field-based sigma values (narrow, wide, axial) [m] for the RC15gV probe at 13.6 MHz: 5 angles from -6 to 6 deg

% sigma_RCA = [32.0596, 170.5005, 36.4731].*1e-6; % ^ same but from the complex PSF measured decorrelation fit
% disp('5 angles from -6 to 6 deg')

% sigma_RCA = [32.431, 211.06, 40.617].*1e-6; % from the complex PSF measured decorrelation fit
% disp('5 angles from -5 to 5 deg')

% sigma_RCA = [39.848, 1249.112, 40.432].*1e-6;
% disp('5 angles from -0.9626 to 0.9626 deg')

sigma_RCA = [37.36, 321.84, 40.53].*1e-6; % from the complex PSF measured decorrelation fit
disp('9 x 2 angles from -4 to 4 deg')

xDim = 1; % Dimension of the data corresponding to x (lateral direction)
yDim = 2; % Dimension of the data corresponding to y (lateral direction)
zDim = 3; % Dimension of the data corresponding to z (axial direction)
fDim = 4; % Dimension of the data corresponding to frequency (or time)

if ~exist('ctp', 'var')
    ctp = 1:3; % Indices of which frequency Components To Process (typically [1, 2, 3]: negative, positive, all)
    ctp_labels = {"Down flows", "Up flows", "All flows"};
end

% Load Jianbo's colormaps
[VzCmap, VzCmapDn, VzCmapUp, pdiCmapUp, PhtmCmap] = Colormaps_fUS;

%% Create a struct for all the relevant processing parameters
dimensionality = 3; % 3D data

wl = P.wl;
k0 = 2*pi/wl;
if ~exist('xp', 'var')
    xp = length(Mcr_voxelRange{1});
    yp = length(Mcr_voxelRange{2});
    zp = length(Mcr_voxelRange{3});
    nTau = Mcr_nTau;
end

nf = P.numFramesPerBuffer;
% if ~exist('tau', 'var')
    tau = 0:1/frameRate:(nTau - 1)/frameRate;
% end

% PP = createStruct(xp, yp, zp, nf, nTau, xDim, yDim, zDim, fDim, dimensionality, faxis, freqMask, frameRate, wl, k0); % Processing Parameters ======> adjust as needed
PP = createStruct(xp, yp, zp, nf, nTau, xDim, yDim, zDim, fDim, dimensionality, frameRate, wl, k0); % Processing Parameters ======> adjust as needed

%% Load the g1 average across superframes and fit it
% useGPU = false; % Use GPU or not for fitting
useGPU = true;

chunkSize = 4096;


% Numerical settings for fitBatchedLM.m (used by all the fits below)
lmPrecision = 'single'; % 'single' or 'double'. Single is ~2x faster on the CPU and much faster on the GPU (double runs at 1/64 rate on GeForce cards)
% lmPrecision = 'double';
lmTol = 1e-10; % Convergence tolerance (relative cost change; the step tolerance is 10x this). fitBatchedLM's own default is 1e-5 for single and 1e-10 for double
% lmTol = 1e-5;

% Solver for the complex fits of the g1 average in this section (single-Gaussian, RCA and combined models):
%   'batched': fitBatchedLM.m, with the settings above
%   'mex':     fitVusMex.m, compiled multithreaded CPU solver, much faster, same model, bounds, window and
%              start point. It also returns R2 / R2_adj / AIC. Uses lmTol, but not useGPU, chunkSize or
%              lmPrecision. Run build_vus_fit_mex once first (needs a C++ compiler and an AVX-512 CPU)
% avgFitter = 'batched';
avgFitter = 'mex';
if ~any(strcmp(avgFitter, {'batched', 'mex'}))
    error('avgFitter must be ''batched'' or ''mex''.')
elseif strcmp(avgFitter, 'mex') && exist('vus_fit_mex', 'file') ~= 3
    error('vus_fit_mex is not compiled. Run build_vus_fit_mex once, then rerun this section.')
end

% Choose and load the g1 superframe average: g1_avg.mat file (from calc_g1_avg.m)
[g1_avg_filename, g1_avg_pathname, ~] = uigetfile('*.mat', 'Select the g1 average file', [PDpath, '\g1_avg.mat']);
load([g1_avg_pathname, g1_avg_filename], 'g1_avg')
g1 = g1_avg; % clear g1_avg;

% voxelTimeseriesGUI(g1, abs(g1(:, :, :, 2)), 'ComplexMode', 'abs', 'Colormap', 'turbo')

if iscell(g1)
    vs = size(g1{3}); 
else
    vs = size(g1);
end
vs = vs(1:end-1); % Volume size [voxels]
num_voxels = prod(vs);

t1i = 2; % Index for tau1 --> 2 for my code, because it calculates g1 starting at tau = 0

% for j = ctp
%     g1{j} = double(g1{j});
% end

% voxelTimeseriesGUI(g1{3}, tempPDI.^0.5, 'ComplexMode', 'abs')

% Create new variables for experimental g1, with spatial dimensions stacked
if iscell(g1)
    g1_exp = cell(size(g1)); % Cell array of experimental g1 data with spatial dimensions vectorized/stacked
    num_voxels = size(g1{3}, xDim)*size(g1{3}, yDim)*size(g1{3}, zDim);
    for j = ctp
        g1_exp{j} = reshape(g1{j}, num_voxels, nTau);
    end
else
    g1_exp = reshape(g1, num_voxels, nTau);
end

if iscell(g1)
    % ---- Loop through directional components and go through the fitting process ---- %
    % for j = ctp
    % for j = 1:2 % Fit only negative and positive frequencies (down and up flows)
    for j = 3
        
        % Axial component of the blood flow's group velocity -- v_zgp
        [Vz0, tau_V] = findVzPhaseDiff(stackData(g1{j}, PP), PP); % v_zgp [m/s]
        % figure; imagesc(squeeze(max(unstackData(Vz0, PP), [], 1))'); colormap(VzCmap); axis equal; colorbar; clim([-30e-3, 30e-3])
        % volumeViewer(abs(unstackData(Vz0, PP)))
    
        % Mesh method for finding v_tgp0
        % [v_zgp0, v_xgp0, p0, DC0, F0, R20] = InitvUS2DParamsWithMesh(g1adj_stacked_j, Vz0, DCR0_j, FR_j, PP, sigma, tau);
        % [Vx0, R2_Vx0] = InitVx0WithMesh2D(stackData(g1{j}, PP), Vz0, DCR0_j, FR0_j, PP, sigma, tau);
        Vt0 = ones(size(Vz0)).* 5e-3; % TESTING: uniform initial v_xgp guess
        % figure; imagesc(unstackData(Vx0, PP)); axis equal; colorbar
    
        % **** TO DO: create a function that looks at the confidence in the
        % angle-based Vt0, and outputs an updated Vt0 if needed, plus searches
        % for the best p0 ****
        
        % Set parameters for findTauDecayed.m
        fp.absolute_tau_ss_cutoff_s = 10e-3;
        fp.too_fast_decay_s = 2e-3;
    
        % Adaptively find the tau range to fit over for each pixel, and another
        % quality mask
        [tau_decayed_ind, voxel_quality] = findTauDecayed(g1_exp{j}, tau, t1i, fp.absolute_tau_ss_cutoff_s, fp.too_fast_decay_s);
        % volumeViewer(unstackData(voxel_quality, PP))
    
        % Another mask
        temp_g1_tau1_mask = squeeze(abs(g1_exp{j}(:, t1i))) > 0.3; % Note: this does not account for the static component
        % volumeViewer(unstackData(temp_g1_tau1_mask, PP))
    
        temp_g1_tau2_mask = squeeze(abs(g1_exp{j}(:, t1i + 1))) > 0.2; % Note: this does not account for the static component
        % volumeViewer(unstackData(temp_g1_tau2_mask, PP))
    
        tempMask = and(temp_g1_tau1_mask, temp_g1_tau2_mask);
    
        % Struct for storing parameters of the different g1 models
        ifpv = zeros(num_voxels, 1); % initial fit parameter value matrix
        fpn_SG = {"v_tgp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (single Gaussian PSF model)
        fit_SG = initFitParamStruct(fpn_SG, ifpv);
        fpn_RCA = {"v_xgp", "v_ygp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (RCA-specific PSF model)
        fit_RCA = initFitParamStruct(fpn_RCA, ifpv);
        fpn_C = {"C", "v_zgp", "F", "DC"}; % Fit parameter names (Combined parameter model)
        fit_C = initFitParamStruct(fpn_C, ifpv);
        
        % Choose the mask to use to fit certain pixels or not
        % maskToUse = overall_mask_stacked; 
        % maskToUse = and(vesselAngleMask, stackData(temp_g1_tau1_mask, PP));
        % maskToUse = and(voxel_quality, tempMask);
        % maskToUse = or(voxel_quality, tempMask);
        % maskToUse = voxel_quality;
        % maskToUse = vesselMask;
        % volumeViewer(unstackData(maskToUse, PP))
        maskToUse = voxel_quality & tempMask & ~flat_g1_mask;
    
        maskToUseTrueInds = find(maskToUse).'; % indices where maskTouse is true
        
        % ---- Use batched solver ---- %
        [s, w] = gaussLegendre01(48);
        % Make vectors for bounds for fit parameters (and store in struct 'fb')
        fb.v_xgp = [0, 250e-3];
        fb.v_ygp = [0, 250e-3];
        fb.v_tgp = sqrt(fb.v_xgp.^2 + fb.v_ygp.^2);
        fb.v_zgp = [-50e-3; 50e-3];
        fb.F = [0, 1];
        fb.DC = [0, 1];
        fb.k = [2, 3];
        fb.a = [0, 1];
        fb.C = [0, Inf];
    
        % Single-Gaussian PSF model
        tic
        fit_SG.lb = [fb.v_tgp(1), fb.v_zgp(1), fb.F(1), fb.DC(1), fb.k(1), fb.a(1)]; % Parameter lower bounds [v_tgp, v_zgp, F, DC, k, a]
        fit_SG.ub = [fb.v_tgp(2), fb.v_zgp(2), fb.F(2), fb.DC(2), fb.k(2), fb.a(2)]; % Parameter upper bounds
        
        fit_SG.xscale = [1e-2 1e-2 1 1 1 1];
        fit_SG.model = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), PP.k0, sigma_SG, s, w);
        % vi   = find(maskToUse);  
        nv = numel(maskToUseTrueInds);
        fit_SG.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_SG.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol);
        fit_SG.x0   = [Vt0(maskToUseTrueInds), Vz0(maskToUseTrueInds), ones(nv, 1), zeros(nv, 1), 2.5*ones(nv, 1), 0.7 .*ones(nv, 1)];
        if strcmp(avgFitter, 'mex')
            [fit_SG.x, fit_SG.cost, ~, fit_SG.conv, st] = fitVusMex('SG', fit_SG.x0, g1_exp{j}(maskToUseTrueInds, :), fit_SG.lb, fit_SG.ub, fit_SG.opts, tau, PP.k0, sigma_SG, s, w);
            fit_SG.R2 = st.R2; fit_SG.R2_adj = st.R2_adj; fit_SG.AIC = st.AIC;
        else
            [fit_SG.x, fit_SG.cost, ~, fit_SG.conv] = fitBatchedLM(fit_SG.model, fit_SG.x0, g1_exp{j}(maskToUseTrueInds, :), fit_SG.lb, fit_SG.ub, fit_SG.opts);
        end
        % [fit_SG.x, fit_SG.cost] = vUS_3D_quad_fitBatched(g1_exp{j}(maskToUseTrueInds,:), tau_decayed_ind(maskToUseTrueInds), Vz0(maskToUseTrueInds), tau, PP.k0, sigma_SG, fit_SG.lb, fit_SG.ub);
        [fit_SG] = storeFitParams(fit_SG, fpn_SG, fit_SG.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        fit_SG.v = sqrt(fit_SG.v_tgp.^2 + fit_SG.v_zgp.^2);
        toc
    
        % RCA-specific PSF model
        tic
        fit_RCA.xscale = [1e-2 1e-2 1e-2 1 1 1 1];
        fit_RCA.lb = [fb.v_xgp(1), fb.v_ygp(1), fb.v_zgp(1), fb.F(1), fb.DC(1), fb.k(1), fb.a(1)]; % Parameter lower bounds [v_xgp, v_ygp, v_zgp, F, DC, k, a]
        fit_RCA.ub = [fb.v_xgp(2), fb.v_ygp(2), fb.v_zgp(2), fb.F(2), fb.DC(2), fb.k(2), fb.a(2)]; % Parameter upper bounds
        fit_RCA.model = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), PP.k0, sigma_RCA, s, w);
        % vi   = find(maskToUse);  
        nv = numel(maskToUseTrueInds);
        fit_RCA.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_RCA.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol);
        fit_RCA.x0   = [Vt0(maskToUseTrueInds), Vt0(maskToUseTrueInds), Vz0(maskToUseTrueInds), ones(nv, 1), zeros(nv, 1), 2.5*ones(nv,1 ), 0.7 .*ones(nv, 1)];
        if strcmp(avgFitter, 'mex')
            [fit_RCA.x, fit_RCA.cost, ~, fit_RCA.conv, st] = fitVusMex('RCA', fit_RCA.x0, g1_exp{j}(maskToUseTrueInds, :), fit_RCA.lb, fit_RCA.ub, fit_RCA.opts, tau, PP.k0, sigma_RCA, s, w);
            fit_RCA.R2 = st.R2; fit_RCA.R2_adj = st.R2_adj; fit_RCA.AIC = st.AIC;
        else
            [fit_RCA.x, fit_RCA.cost, ~, fit_RCA.conv] = fitBatchedLM(fit_RCA.model, fit_RCA.x0, g1_exp{j}(maskToUseTrueInds, :), fit_RCA.lb, fit_RCA.ub, fit_RCA.opts);
        end
        [fit_RCA] = storeFitParams(fit_RCA, fpn_RCA, fit_RCA.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        fit_RCA.v = sqrt(fit_RCA.v_xgp.^2 + fit_RCA.v_ygp.^2 + fit_RCA.v_zgp.^2);
        toc
    
        % Combined parameter model
        fit_C.lb = [fb.C(1), fb.v_zgp(1), fb.F(1), fb.DC(1)];
        fit_C.ub = [fb.C(2), fb.v_zgp(2), fb.F(2), fb.DC(2)];
        fit_C.x0 = [500*ones(nv, 1), Vz0(maskToUseTrueInds), ones(nv, 1), zeros(nv, 1)];
        fit_C.xscale = [500, 1e-2, 1, 1];  % C in units of 500 (its typical magnitude), v_zgp x10mm/s, F, DC
    
        fit_C.model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), PP.k0);
        fit_C.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', t1i, 'jacobian', 'analytic', 'xscale', fit_C.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol);
        tic
        if strcmp(avgFitter, 'mex')
            [fit_C.x, fit_C.cost, ~, fit_C.conv, st] = fitVusMex('C', fit_C.x0, g1_exp{j}(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts, tau, PP.k0, [], [], []);
            fit_C.R2 = st.R2; fit_C.R2_adj = st.R2_adj; fit_C.AIC = st.AIC;
        else
            [fit_C.x, fit_C.cost, ~, fit_C.conv] = fitBatchedLM(fit_C.model, fit_C.x0, g1_exp{j}(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts);
        end
        [fit_C] = storeFitParams(fit_C, fpn_C, fit_C.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        toc
       
    end
else
    % Axial component of the blood flow's group velocity -- v_zgp
        [Vz0, tau_V, flat_g1_mask] = findVzPhaseDiff(stackData(g1, PP), PP); % v_zgp [m/s]
        % figure; imagesc(squeeze(max(unstackData(Vz0, PP), [], 1))'); colormap(VzCmap); axis equal; colorbar; clim([-30e-3, 30e-3])
        % volumeViewer(abs(unstackData(Vz0, PP)))
    
        % Mesh method for finding v_tgp0
        % [v_zgp0, v_xgp0, p0, DC0, F0, R20] = InitvUS2DParamsWithMesh(g1adj_stacked_j, Vz0, DCR0_j, FR_j, PP, sigma, tau);
        % [Vx0, R2_Vx0] = InitVx0WithMesh2D(stackData(g1{j}, PP), Vz0, DCR0_j, FR0_j, PP, sigma, tau);
        Vt0 = ones(size(Vz0)).* 5e-3; % TESTING: uniform initial v_xgp guess
        % figure; imagesc(unstackData(Vx0, PP)); axis equal; colorbar
    
        % **** TO DO: create a function that looks at the confidence in the
        % angle-based Vt0, and outputs an updated Vt0 if needed, plus searches
        % for the best p0 ****
        
        % Set parameters for findTauDecayed.m
        fp.absolute_tau_ss_cutoff_s = 25e-3;
        fp.too_fast_decay_s = 5e-3;
    
        % Adaptively find the tau range to fit over for each pixel, and another
        % quality mask
        % [tau_decayed_ind, voxel_quality] = findTauDecayed(g1_exp, tau, t1i, fp.absolute_tau_ss_cutoff_s, fp.too_fast_decay_s);
        [tau_decayed_ind, voxel_quality] = findTauDecayed(g1_exp, tau, t1i, fp.absolute_tau_ss_cutoff_s, fp.too_fast_decay_s, PP); % For testing
        % volumeViewer(unstackData(voxel_quality, PP))
        % voxelTimeseriesGUI(g1_avg, unstackData(voxel_quality, PP), 'ComplexMode', 'abs', 'Colormap', 'gray')
        tau_decayed_ind = ones(num_voxels, 1).*length(tau);

        % Another mask
        temp_g1_tau1_mask = squeeze(abs(g1_exp(:, t1i))) > 0.2; % Note: this does not account for the static component
        % volumeViewer(unstackData(temp_g1_tau1_mask, PP))
        % voxelTimeseriesGUI(g1_avg, unstackData(temp_g1_tau1_mask, PP), 'ComplexMode', 'abs', 'Colormap', 'gray')
    
        temp_g1_tau2_mask = squeeze(abs(g1_exp(:, t1i + 1))) > 0.15; % Note: this does not account for the static component
        % volumeViewer(unstackData(temp_g1_tau2_mask, PP))
        % voxelTimeseriesGUI(g1_avg, unstackData(temp_g1_tau2_mask, PP), 'ComplexMode', 'abs', 'Colormap', 'turbo')

        tempMask = and(temp_g1_tau1_mask, temp_g1_tau2_mask);
        % volumeViewer(unstackData(tempMask, PP))
        % voxelTimeseriesGUI(g1_avg, unstackData(tempMask, PP), 'ComplexMode', 'abs', 'Colormap', 'gray')

        % Struct for storing parameters of the different g1 models
        ifpv = zeros(num_voxels, 1); % initial fit parameter value matrix
        fpn_SG = {"v_tgp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (single Gaussian PSF model)
        fit_SG = initFitParamStruct(fpn_SG, ifpv);
        fpn_RCA = {"v_xgp", "v_ygp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (RCA-specific PSF model)
        fit_RCA = initFitParamStruct(fpn_RCA, ifpv);
        fpn_C = {"C", "v_zgp", "F", "DC"}; % Fit parameter names (Combined parameter model)
        fit_C = initFitParamStruct(fpn_C, ifpv);
        
        % Choose the mask to use to fit certain pixels or not
        % maskToUse = overall_mask_stacked; 
        % maskToUse = and(vesselAngleMask, stackData(temp_g1_tau1_mask, PP));
        % maskToUse = and(voxel_quality, tempMask);
        % maskToUse = or(voxel_quality, tempMask); %
        % maskToUse = voxel_quality;
        % maskToUse = vesselMask;
        % maskToUse = true(vs);
        % maskToUse = voxel_quality & tempMask & ~flat_g1_mask;
        maskToUse = voxel_quality & tempMask;

        % volumeViewer(double(unstackData(maskToUse, PP)))
        voxelTimeseriesGUI(g1_avg, unstackData(maskToUse, PP), 'ComplexMode', 'abs', 'Colormap', 'gray', 'Time', tau)

        maskToUseTrueInds = find(maskToUse).'; % indices where maskTouse is true
        
        % ---- Use batched solver ---- %
        [s, w] = gaussLegendre01(48);
        % Make vectors for bounds for fit parameters (and store in struct 'fb')
        fb.v_xgp = [0, 250e-3];
        fb.v_ygp = [0, 250e-3];
        fb.v_tgp = sqrt(fb.v_xgp.^2 + fb.v_ygp.^2);
        fb.v_zgp = [-50e-3; 50e-3];
        fb.F = [0, 1];
        fb.DC = [0, 1];
        fb.k = [2, 3];
        fb.a = [0, 1];
        fb.C = [0, Inf];
    
        % Single-Gaussian PSF model
        tic
        fit_SG.lb = [fb.v_tgp(1), fb.v_zgp(1), fb.F(1), fb.DC(1), fb.k(1), fb.a(1)]; % Parameter lower bounds [v_tgp, v_zgp, F, DC, k, a]
        fit_SG.ub = [fb.v_tgp(2), fb.v_zgp(2), fb.F(2), fb.DC(2), fb.k(2), fb.a(2)]; % Parameter upper bounds
        
        fit_SG.xscale = [1e-2 1e-2 1 1 1 1];
        fit_SG.model = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), PP.k0, sigma_SG, s, w);
        % vi   = find(maskToUse);  
        nv = numel(maskToUseTrueInds);
        fit_SG.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_SG.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol, 'chunkSize', chunkSize);
        fit_SG.x0   = [Vt0(maskToUseTrueInds), Vz0(maskToUseTrueInds), ones(nv, 1), zeros(nv, 1), 2.5*ones(nv, 1), 0.7 .*ones(nv, 1)];
        if strcmp(avgFitter, 'mex')
            [fit_SG.x, fit_SG.cost, ~, fit_SG.conv, st] = fitVusMex('SG', fit_SG.x0, g1_exp(maskToUseTrueInds, :), fit_SG.lb, fit_SG.ub, fit_SG.opts, tau, PP.k0, sigma_SG, s, w);
            fit_SG.R2 = st.R2; fit_SG.R2_adj = st.R2_adj; fit_SG.AIC = st.AIC;
        else
            [fit_SG.x, fit_SG.cost, ~, fit_SG.conv] = fitBatchedLM(fit_SG.model, fit_SG.x0, g1_exp(maskToUseTrueInds, :), fit_SG.lb, fit_SG.ub, fit_SG.opts);
        end
        % [fit_SG.x, fit_SG.cost] = vUS_3D_quad_fitBatched(g1_exp{j}(maskToUseTrueInds,:), tau_decayed_ind(maskToUseTrueInds), Vz0(maskToUseTrueInds), tau, PP.k0, sigma_SG, fit_SG.lb, fit_SG.ub);
        [fit_SG] = storeFitParams(fit_SG, fpn_SG, fit_SG.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        fit_SG.v = sqrt(fit_SG.v_tgp.^2 + fit_SG.v_zgp.^2);
        toc
        % voxelTimeseriesGUI(g1_avg, fit_SG.v, 'ComplexMode', 'abs', 'Colormap', 'turbo', 'Time', tau, 'Clim', [0, 50e-3])
    
        % RCA-specific PSF model
        tic
        fit_RCA.xscale = [1e-2 1e-2 1e-2 1 1 1 1];
        fit_RCA.lb = [fb.v_xgp(1), fb.v_ygp(1), fb.v_zgp(1), fb.F(1), fb.DC(1), fb.k(1), fb.a(1)]; % Parameter lower bounds [v_xgp, v_ygp, v_zgp, F, DC, k, a]
        fit_RCA.ub = [fb.v_xgp(2), fb.v_ygp(2), fb.v_zgp(2), fb.F(2), fb.DC(2), fb.k(2), fb.a(2)]; % Parameter upper bounds
        fit_RCA.model = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), PP.k0, sigma_RCA, s, w);
        % vi   = find(maskToUse);  
        nv = numel(maskToUseTrueInds);
        fit_RCA.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_RCA.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol, 'chunkSize', chunkSize);
        fit_RCA.x0   = [Vt0(maskToUseTrueInds), Vt0(maskToUseTrueInds).*0.5, Vz0(maskToUseTrueInds), ones(nv, 1), zeros(nv, 1), 2.5*ones(nv,1 ), 0.7 .*ones(nv, 1)]; % Avoid symmetric start for Vx0, Vy0
        if strcmp(avgFitter, 'mex')
            [fit_RCA.x, fit_RCA.cost, ~, fit_RCA.conv, st] = fitVusMex('RCA', fit_RCA.x0, g1_exp(maskToUseTrueInds, :), fit_RCA.lb, fit_RCA.ub, fit_RCA.opts, tau, PP.k0, sigma_RCA, s, w);
            fit_RCA.R2 = st.R2; fit_RCA.R2_adj = st.R2_adj; fit_RCA.AIC = st.AIC;
        else
            [fit_RCA.x, fit_RCA.cost, ~, fit_RCA.conv] = fitBatchedLM(fit_RCA.model, fit_RCA.x0, g1_exp(maskToUseTrueInds, :), fit_RCA.lb, fit_RCA.ub, fit_RCA.opts);
        end
        [fit_RCA] = storeFitParams(fit_RCA, fpn_RCA, fit_RCA.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        fit_RCA.v = sqrt(fit_RCA.v_xgp.^2 + fit_RCA.v_ygp.^2 + fit_RCA.v_zgp.^2);
        toc
        % voxelTimeseriesGUI(g1_avg, fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'turbo', 'Time', tau, 'Clim', [0, 50e-3])
    
        % Combined parameter model
        fit_C.lb = [fb.C(1), fb.v_zgp(1), fb.F(1), fb.DC(1)];
        fit_C.ub = [fb.C(2), fb.v_zgp(2), fb.F(2), fb.DC(2)];
        fit_C.x0 = [500*ones(nv, 1), Vz0(maskToUseTrueInds), ones(nv, 1), zeros(nv, 1)];
        fit_C.xscale = [500, 1e-2, 1, 1];  % C in units of 500 (its typical magnitude), v_zgp x10mm/s, F, DC
    
        fit_C.model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), PP.k0);
        fit_C.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', t1i, 'jacobian', 'analytic', 'xscale', fit_C.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol, 'chunkSize', chunkSize);
        tic
        if strcmp(avgFitter, 'mex')
            [fit_C.x, fit_C.cost, ~, fit_C.conv, st] = fitVusMex('C', fit_C.x0, g1_exp(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts, tau, PP.k0, [], [], []);
            fit_C.R2 = st.R2; fit_C.R2_adj = st.R2_adj; fit_C.AIC = st.AIC;
        else
            [fit_C.x, fit_C.cost, ~, fit_C.conv] = fitBatchedLM(fit_C.model, fit_C.x0, g1_exp(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts);
        end
        [fit_C] = storeFitParams(fit_C, fpn_C, fit_C.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        toc
end

fit_sfa = createStruct(fit_SG, fit_RCA, fit_C, fpn_SG, fpn_RCA, fpn_C, maskToUse, maskToUseTrueInds, s, w, fb, nv, vs, num_voxels, t1i, tau_decayed_ind, voxel_quality);


% [temp_fitted_g1, ~] = vUS_3D_quad_RCA_xy_batchModel(fit_sfa.fit_RCA.x .', tau, PP.k0, sigma_RCA, s, w); % Calculates for only the fitted pixels
% test_g1 = zeros(size(maskToUse, 1), nTau);
% test_g1(maskToUseTrueInds, :) = temp_fitted_g1.';
% test_g1_unstacked = unstackData(test_g1, PP);
% % voxelTimeseriesGUI({g1{3}, test_g1_unstacked}, abs(test_g1_unstacked(:, :, :, 2)), 'ComplexMode', 'abs', 'Colormap', 'turbo')
% % voxelTimeseriesGUI({g1{3}, test_g1_unstacked},  fit_sfa.fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'turbo')
% voxelTimeseriesGUI({g1, test_g1_unstacked},  fit_sfa.fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'turbo', 'CLim', [0, 40e-3])

% For testing: look at the fits for the averaged g1
[temp_g1_model_RCA_stacked, ~] = vUS_3D_quad_RCA_xy_batchModel(fit_sfa.fit_RCA.x .', tau, PP.k0, sigma_RCA, s, w); % Calculates for only the fitted pixels

% Test plotting
test_g1 = zeros(size(maskToUse, 1), nTau);
test_g1(maskToUseTrueInds, :) = temp_g1_model_RCA_stacked.';
test_g1_unstacked = unstackData(test_g1, PP);
% voxelTimeseriesGUI({g1_avg{3}, test_g1_unstacked}, fit_sfa.fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'turbo')
voxelTimeseriesGUI({g1_avg, test_g1_unstacked}, fit_sfa.fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'turbo', 'CLim', [0, 50e-3])
clearvars test_g1 test_g1_unstacked

% Calculate fitting quality metrics
if strcmp(avgFitter, 'batched')   % 'mex' already filled R2, R2_adj and AIC above
    [temp_g1_model_SG_stacked, ~] = vUS_3D_quad_batchModel(fit_sfa.fit_SG.x .', tau, PP.k0, sigma_SG, s, w);
    [temp_g1_model_C_stacked, ~] = vUS_3D_combined_batchModel(fit_sfa.fit_C.x .', tau, PP.k0);

    if iscell(g1)
        g1_exp_to_use = g1_exp{3};
    else
        g1_exp_to_use = g1_exp;
    end
    tau_mask = (fit_sfa.t1i:nTau);
    fit_sfa.fit_SG.R2 = calcR2(temp_g1_model_SG_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2);
    fit_sfa.fit_RCA.R2 = calcR2(temp_g1_model_RCA_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2);
    fit_sfa.fit_C.R2 = calcR2(temp_g1_model_C_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2);

    fit_sfa.fit_SG.R2_adj = calcR2_adj(temp_g1_model_SG_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
    fit_sfa.fit_RCA.R2_adj = calcR2_adj(temp_g1_model_RCA_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
    fit_sfa.fit_C.R2_adj = calcR2_adj(temp_g1_model_C_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));

    fit_sfa.fit_SG.AIC = calcAIC(temp_g1_model_SG_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
    fit_sfa.fit_RCA.AIC = calcAIC(temp_g1_model_RCA_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
    fit_sfa.fit_C.AIC = calcAIC(temp_g1_model_C_stacked(tau_mask, :).', g1_exp_to_use(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));
end
clearvars g1_exp_to_use temp_g1_model_SG_stacked temp_g1_model_RCA_stacked temp_g1_model_C_stacked

save([PDpath, 'fit_sfa.mat'], 'fit_sfa')
clearvars fit_SG fit_RCA fit_C

%% g1 average: magnitude-only re-fit of the voxels with low axial velocity (compared to Vtot)
% % Fits abs(g1) with magnitudeModel.m (analytic Jacobian). Needs fit_sfa, g1_exp, Vt0 and Vz0 from the
% % sections above. Results go to fit_sfa.fit_SG_laf and fit_sfa.fit_RCA_laf (laf = low axial flow);
% % the complex fits are not overwritten.
% % NOTE: abs(g1) is the same for +v_zgp and -v_zgp, so the sign of the re-fitted v_zgp comes from the
% % initial guess Vz0, not from the data.
% refitMagOnly = true;   % Set to false to skip this section
% lowVzFraction = 0.1;   % Re-fit voxels with |v_zgp| < lowVzFraction * v
% magMaxIter = 1000;     % abs(g1) fits converge more slowly than complex fits (default of fitBatchedLM is 300)
% 
% if refitMagOnly
%     if iscell(g1)
%         g1_exp_laf = g1_exp{3};
%     else
%         g1_exp_laf = g1_exp;
%     end
%     tau_mask = (fit_sfa.t1i:nTau);
%     ifpv = zeros(fit_sfa.num_voxels, 1); % initial fit parameter value matrix
% 
%     % ---- Single-Gaussian PSF model ---- %
%     tic
%     inds = find(stackData(abs(fit_sfa.fit_SG.v_zgp) < lowVzFraction.*abs(fit_sfa.fit_SG.v), PP)).';
%     n_laf = numel(inds);
%     base_model = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), PP.k0, sigma_SG, fit_sfa.s, fit_sfa.w);
% 
%     fit_SG_laf = initFitParamStruct(fit_sfa.fpn_SG, ifpv);
%     fit_SG_laf.maskToUseTrueInds = inds;
%     fit_SG_laf.lb = fit_sfa.fit_SG.lb;
%     fit_SG_laf.ub = fit_sfa.fit_SG.ub;
%     fit_SG_laf.xscale = fit_sfa.fit_SG.xscale;
%     fit_SG_laf.model = @(X, cols) magnitudeModel(base_model, X, cols);
%     fit_SG_laf.opts = struct('window', fit_sfa.tau_decayed_ind(inds), 't1i', fit_sfa.t1i, 'jacobian', 'analytic', 'xscale', fit_SG_laf.xscale, 'maxIter', magMaxIter, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol, 'chunkSize', chunkSize);
%     fit_SG_laf.x0 = [Vt0(inds), Vz0(inds), ones(n_laf, 1), zeros(n_laf, 1), 2.5*ones(n_laf, 1), 0.7.*ones(n_laf, 1)]; % [v_tgp, v_zgp, F, DC, k, a]
%     [fit_SG_laf.x, fit_SG_laf.cost, ~, fit_SG_laf.conv] = fitBatchedLM(fit_SG_laf.model, fit_SG_laf.x0, abs(g1_exp_laf(inds, :)), fit_SG_laf.lb, fit_SG_laf.ub, fit_SG_laf.opts);
%     fit_SG_laf = storeFitParams(fit_SG_laf, fit_sfa.fpn_SG, fit_SG_laf.x, inds, PP); % Store/parse fitted parameters
%     fit_SG_laf.v = sqrt(fit_SG_laf.v_tgp.^2 + fit_SG_laf.v_zgp.^2);
% 
%     % Fit quality on abs(g1), for the new magnitude fit and the earlier complex fit of the same voxels
%     [~, rows] = ismember(inds, fit_sfa.maskToUseTrueInds);
%     data_mag = abs(g1_exp_laf(inds, tau_mask));
%     model_mag = fit_SG_laf.model(fit_SG_laf.x .', 1:nTau);
%     model_cplx = fit_SG_laf.model(fit_sfa.fit_SG.x(rows, :).', 1:nTau);
%     np = numel(fit_sfa.fpn_SG);
%     fit_SG_laf.R2 = calcR2(model_mag(tau_mask, :).', data_mag, 2);
%     fit_SG_laf.R2_adj = calcR2_adj(model_mag(tau_mask, :).', data_mag, 2, np);
%     fit_SG_laf.AIC = calcAIC(model_mag(tau_mask, :).', data_mag, 2, np);
%     fit_SG_laf.R2_complexFit = calcR2(model_cplx(tau_mask, :).', data_mag, 2);
%     fit_SG_laf.R2_adj_complexFit = calcR2_adj(model_cplx(tau_mask, :).', data_mag, 2, np);
%     fit_SG_laf.AIC_complexFit = calcAIC(model_cplx(tau_mask, :).', data_mag, 2, np);
%     fprintf('SG: re-fit %d voxels (%.1f%% converged). Median R2 on abs(g1): complex fit %.3f, magnitude fit %.3f\n', ...
%         n_laf, 100*mean(fit_SG_laf.conv), median(fit_SG_laf.R2_complexFit), median(fit_SG_laf.R2))
%     fit_sfa.fit_SG_laf = fit_SG_laf;
%     toc
% 
%     % ---- RCA-specific PSF model ---- %
%     tic
%     inds = find(stackData(abs(fit_sfa.fit_RCA.v_zgp) < lowVzFraction.*abs(fit_sfa.fit_RCA.v), PP)).';
%     n_laf = numel(inds);
%     base_model = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), PP.k0, sigma_RCA, fit_sfa.s, fit_sfa.w);
% 
%     fit_RCA_laf = initFitParamStruct(fit_sfa.fpn_RCA, ifpv);
%     fit_RCA_laf.maskToUseTrueInds = inds;
%     fit_RCA_laf.lb = fit_sfa.fit_RCA.lb;
%     fit_RCA_laf.ub = fit_sfa.fit_RCA.ub;
%     fit_RCA_laf.xscale = fit_sfa.fit_RCA.xscale;
%     fit_RCA_laf.model = @(X, cols) magnitudeModel(base_model, X, cols);
%     fit_RCA_laf.opts = struct('window', fit_sfa.tau_decayed_ind(inds), 't1i', fit_sfa.t1i, 'jacobian', 'analytic', 'xscale', fit_RCA_laf.xscale, 'maxIter', magMaxIter, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol, 'chunkSize', chunkSize);
%     fit_RCA_laf.x0 = [Vt0(inds), Vt0(inds), Vz0(inds), ones(n_laf, 1), zeros(n_laf, 1), 2.5*ones(n_laf, 1), 0.7.*ones(n_laf, 1)]; % [v_xgp, v_ygp, v_zgp, F, DC, k, a]
%     [fit_RCA_laf.x, fit_RCA_laf.cost, ~, fit_RCA_laf.conv] = fitBatchedLM(fit_RCA_laf.model, fit_RCA_laf.x0, abs(g1_exp_laf(inds, :)), fit_RCA_laf.lb, fit_RCA_laf.ub, fit_RCA_laf.opts);
%     fit_RCA_laf = storeFitParams(fit_RCA_laf, fit_sfa.fpn_RCA, fit_RCA_laf.x, inds, PP); % Store/parse fitted parameters
%     fit_RCA_laf.v = sqrt(fit_RCA_laf.v_xgp.^2 + fit_RCA_laf.v_ygp.^2 + fit_RCA_laf.v_zgp.^2);
% 
%     % Fit quality on abs(g1), for the new magnitude fit and the earlier complex fit of the same voxels
%     [~, rows] = ismember(inds, fit_sfa.maskToUseTrueInds);
%     data_mag = abs(g1_exp_laf(inds, tau_mask));
%     model_mag = fit_RCA_laf.model(fit_RCA_laf.x .', 1:nTau);
%     model_cplx = fit_RCA_laf.model(fit_sfa.fit_RCA.x(rows, :).', 1:nTau);
%     np = numel(fit_sfa.fpn_RCA);
%     fit_RCA_laf.R2 = calcR2(model_mag(tau_mask, :).', data_mag, 2);
%     fit_RCA_laf.R2_adj = calcR2_adj(model_mag(tau_mask, :).', data_mag, 2, np);
%     fit_RCA_laf.AIC = calcAIC(model_mag(tau_mask, :).', data_mag, 2, np);
%     fit_RCA_laf.R2_complexFit = calcR2(model_cplx(tau_mask, :).', data_mag, 2);
%     fit_RCA_laf.R2_adj_complexFit = calcR2_adj(model_cplx(tau_mask, :).', data_mag, 2, np);
%     fit_RCA_laf.AIC_complexFit = calcAIC(model_cplx(tau_mask, :).', data_mag, 2, np);
%     fprintf('RCA: re-fit %d voxels (%.1f%% converged). Median R2 on abs(g1): complex fit %.3f, magnitude fit %.3f\n', ...
%         n_laf, 100*mean(fit_RCA_laf.conv), median(fit_RCA_laf.R2_complexFit), median(fit_RCA_laf.R2))
%     fit_sfa.fit_RCA_laf = fit_RCA_laf;
%     toc
% 
%     % save([PDpath, 'fit_sfa.mat'], 'fit_sfa')
%     % clearvars g1_exp_laf tau_mask ifpv inds n_laf rows base_model data_mag model_mag model_cplx np fit_SG_laf fit_RCA_laf
% end
% 
% %% g1 average: plot data vs. complex fit vs. magnitude fit for the re-fit (low axial velocity) voxels
% % One viewer per PSF model. The traces are |g1| (time axis in ms); the Re vs Im panel shows the data and
% % the complex fit (the magnitude fit has no phase). The displayed volume is the total speed from the
% % magnitude fit, so click on a nonzero voxel: voxels that were not re-fit are 0, and so are their models.
% if iscell(g1)
%     g1_plot = g1{3};
% else
%     g1_plot = g1;
% end
% 
% % Single-Gaussian PSF model
% inds = fit_sfa.fit_SG_laf.maskToUseTrueInds;
% [~, rows] = ismember(inds, fit_sfa.maskToUseTrueInds);
% g1_cplxFit = zeros(fit_sfa.num_voxels, nTau);
% g1_magFit = zeros(fit_sfa.num_voxels, nTau);
% g1_cplxFit(inds, :) = vUS_3D_quad_batchModel(fit_sfa.fit_SG.x(rows, :).', tau, PP.k0, sigma_SG, fit_sfa.s, fit_sfa.w).';
% g1_magFit(inds, :) = fit_sfa.fit_SG_laf.model(fit_sfa.fit_SG_laf.x .', 1:nTau).';
% voxelTimeseriesGUI({g1_plot, unstackData(g1_cplxFit, PP), unstackData(g1_magFit, PP)}, fit_sfa.fit_SG_laf.v, ...
%     'DataNames', {'Data', 'SG complex fit', 'SG magnitude fit'}, 'Time', tau.*1e3, ...
%     'ComplexMode', 'abs', 'Colormap', 'turbo', 'CLim', [0, 40e-3])
% 
% % RCA-specific PSF model
% inds = fit_sfa.fit_RCA_laf.maskToUseTrueInds;
% [~, rows] = ismember(inds, fit_sfa.maskToUseTrueInds);
% g1_cplxFit = zeros(fit_sfa.num_voxels, nTau);
% g1_magFit = zeros(fit_sfa.num_voxels, nTau);
% g1_cplxFit(inds, :) = vUS_3D_quad_RCA_xy_batchModel(fit_sfa.fit_RCA.x(rows, :).', tau, PP.k0, sigma_RCA, fit_sfa.s, fit_sfa.w).';
% g1_magFit(inds, :) = fit_sfa.fit_RCA_laf.model(fit_sfa.fit_RCA_laf.x .', 1:nTau).';
% voxelTimeseriesGUI({g1_plot, unstackData(g1_cplxFit, PP), unstackData(g1_magFit, PP)}, fit_sfa.fit_RCA_laf.v, ...
%     'DataNames', {'Data', 'RCA complex fit', 'RCA magnitude fit'}, 'Time', tau.*1e3, ...
%     'ComplexMode', 'abs', 'Colormap', 'turbo', 'CLim', [0, 40e-3])
% clearvars g1_plot g1_cplxFit g1_magFit inds rows
% 
% %% FOR THE g1 AVERAGE - RE-FIT VOXELS WITH LOW Vz (compared to Vtot) - magnitude only!!!
% % mask_RCA = abs(fit_RCA.v_zgp) < 0.1*abs(fit_RCA.v);
% % mask_SG = abs(fit_SG.v_zgp) < 0.1*abs(fit_SG.v);
% mask_RCA = stackData(abs(fit_RCA.v_zgp) < 0.1*abs(fit_RCA.v), PP);
% mask_SG = stackData(abs(fit_SG.v_zgp) < 0.1*abs(fit_SG.v), PP);
% 
% 
% % Struct for storing parameters of the different g1 models - low axial flow versions
% ifpv = zeros(num_voxels, 1); % initial fit parameter value matrix
% fit_SG_laf = initFitParamStruct(fpn_SG, ifpv);
% fit_RCA_laf = initFitParamStruct(fpn_RCA, ifpv);
% % fit_C = initFitParamStruct(fpn_C, ifpv);
% 
% % maskToUseTrueInds = find(maskToUse).'; % indices where maskTouse is true
% 
% % ---- Use batched solver ---- %
% [s, w] = gaussLegendre01(48);
% % Make vectors for bounds for fit parameters (and store in struct 'fb')
% fb.v_xgp = [0, 250e-3];
% fb.v_ygp = [0, 250e-3];
% fb.v_tgp = sqrt(fb.v_xgp.^2 + fb.v_ygp.^2);
% fb.v_zgp = [-50e-3; 50e-3];
% fb.F = [0, 1];
% fb.DC = [0, 1];
% fb.k = [2, 3];
% fb.a = [0, 1];
% fb.C = [0, Inf];
% 
% % Single-Gaussian PSF model
% tic
% fit_SG_laf.lb = [fb.v_tgp(1), fb.v_zgp(1), fb.F(1), fb.DC(1), fb.k(1), fb.a(1)]; % Parameter lower bounds [v_tgp, v_zgp, F, DC, k, a]
% fit_SG_laf.ub = [fb.v_tgp(2), fb.v_zgp(2), fb.F(2), fb.DC(2), fb.k(2), fb.a(2)]; % Parameter upper bounds
% 
% fit_SG_laf.xscale = [1e-2 1e-2 1 1 1 1];
% fit_SG_laf.model = @(X, cols) abs(vUS_3D_quad_batchModel(X, tau(cols), PP.k0, sigma_SG, s, w));
% % vi   = find(maskToUse);  
% maskToUseTrueInds_SG_laf = find(mask_SG).';
% nv_SG_laf = numel(maskToUseTrueInds_SG_laf);
% fit_SG_laf.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds_SG_laf), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_SG_laf.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol);
% fit_SG_laf.x0   = [Vt0(maskToUseTrueInds_SG_laf), Vz0(maskToUseTrueInds_SG_laf), ones(nv_SG_laf, 1), zeros(nv_SG_laf, 1), 2.5*ones(nv_SG_laf, 1), 0.7 .*ones(nv_SG_laf, 1)];
% [fit_SG_laf.x, fit_SG_laf.cost, ~, fit_SG_laf.conv] = fitBatchedLM(fit_SG_laf.model, fit_SG_laf.x0, abs(g1_exp(maskToUseTrueInds_SG_laf, :)), fit_SG_laf.lb, fit_SG_laf.ub, fit_SG_laf.opts);    
% % [fit_SG.x, fit_SG.cost] = vUS_3D_quad_fitBatched(g1_exp{j}(maskToUseTrueInds,:), tau_decayed_ind(maskToUseTrueInds), Vz0(maskToUseTrueInds), tau, PP.k0, sigma_SG, fit_SG.lb, fit_SG.ub);
% [fit_SG_laf] = storeFitParams(fit_SG_laf, fpn_SG, fit_SG_laf.x, maskToUseTrueInds_SG_laf, PP); % Store/parse fitted parameters
% fit_SG_laf.v = sqrt(fit_SG_laf.v_tgp.^2 + fit_SG_laf.v_zgp.^2);
% toc
% 
% % RCA-specific PSF model
% tic
% fit_RCA_laf.xscale = [1e-2 1e-2 1e-2 1 1 1 1];
% fit_RCA_laf.lb = [fb.v_xgp(1), fb.v_ygp(1), fb.v_zgp(1), fb.F(1), fb.DC(1), fb.k(1), fb.a(1)]; % Parameter lower bounds [v_xgp, v_ygp, v_zgp, F, DC, k, a]
% fit_RCA_laf.ub = [fb.v_xgp(2), fb.v_ygp(2), fb.v_zgp(2), fb.F(2), fb.DC(2), fb.k(2), fb.a(2)]; % Parameter upper bounds
% fit_RCA_laf.model = @(X, cols) abs(vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), PP.k0, sigma_RCA, s, w));
% maskToUseTrueInds_RCA_laf = find(mask_RCA).';
% nv_RCA_laf = numel(maskToUseTrueInds_RCA_laf);
% fit_RCA_laf.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds_RCA_laf), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_RCA_laf.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol);
% fit_RCA_laf.x0   = [Vt0(maskToUseTrueInds_RCA_laf), Vt0(maskToUseTrueInds_RCA_laf), Vz0(maskToUseTrueInds_RCA_laf), ones(nv_RCA_laf, 1), zeros(nv_RCA_laf, 1), 2.5*ones(nv_RCA_laf, 1), 0.7 .*ones(nv_RCA_laf, 1)];
% [fit_RCA_laf.x, fit_RCA_laf.cost, ~, fit_RCA_laf.conv] = fitBatchedLM(fit_RCA_laf.model, fit_RCA_laf.x0, abs(g1_exp(maskToUseTrueInds_RCA_laf, :)), fit_RCA_laf.lb, fit_RCA_laf.ub, fit_RCA_laf.opts);
% [fit_RCA_laf] = storeFitParams(fit_RCA_laf, fpn_RCA, fit_RCA_laf.x, maskToUseTrueInds_RCA_laf, PP); % Store/parse fitted parameters
% fit_RCA_laf.v = sqrt(fit_RCA_laf.v_xgp.^2 + fit_RCA_laf.v_ygp.^2 + fit_RCA_laf.v_zgp.^2);
% toc
% 
% % % Combined parameter model
% % fit_C.lb = [fb.C(1), fb.v_zgp(1), fb.F(1), fb.DC(1)];
% % fit_C.ub = [fb.C(2), fb.v_zgp(2), fb.F(2), fb.DC(2)];
% % fit_C.x0 = [500*ones(nv, 1), Vz0(maskToUseTrueInds), ones(nv, 1), zeros(nv, 1)];
% % fit_C.xscale = [500, 1e-2, 1, 1];  % C in units of 500 (its typical magnitude), v_zgp x10mm/s, F, DC
% % 
% % fit_C.model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), PP.k0);
% % fit_C.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', t1i, 'jacobian', 'analytic', 'xscale', fit_C.xscale, 'useGPU', useGPU, 'precision', lmPrecision, 'tol', lmTol);
% % tic
% % [fit_C.x, fit_C.cost, ~, fit_C.conv] = fitBatchedLM(fit_C.model, fit_C.x0, g1_exp(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts);
% % [fit_C] = storeFitParams(fit_C, fpn_C, fit_C.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
% % toc

%% Load and fit each individual superframe, with some parameters constrained by what the superframe average fit suggests
% (NOT CELL VERSION)

% Solver for the fits in this section (single-Gaussian, RCA and combined models):
%   'batched': fitBatchedLM.m, with the GPU/precision settings saved in fit_sfa's opts
%   'mex':     fitVusMex.m, compiled multithreaded CPU solver, much faster, same model, bounds, window and
%              start point. It also returns R2 / R2_adj / AIC, so the model curves are not evaluated
%              in MATLAB. Run build_vus_fit_mex once first (needs a C++ compiler and an AVX-512 CPU)
% perFrameFitter = 'batched';
perFrameFitter = 'mex';
if ~any(strcmp(perFrameFitter, {'batched', 'mex'}))
    error('perFrameFitter must be ''batched'' or ''mex''.')
elseif strcmp(perFrameFitter, 'mex') && exist('vus_fit_mex', 'file') ~= 3
    error('vus_fit_mex is not compiled. Run build_vus_fit_mex once, then rerun this section.')
end

% Prompt for parameter user input
if ~exist('numBlocks', 'var')
    filesToFitPrompt = {'Start block', 'End block'};
    filesToFitDefaults = {'1', ''};
    filesToFitUserInput = inputdlg(filesToFitPrompt, 'Input Parameters', 1, filesToFitDefaults);
    startBlock = str2double(filesToFitUserInput{1});
    endBlock = str2double(filesToFitUserInput{2});
    clearvars filesToFitPrompt filesToFitDefaults filesToFitUserInput
    numBlocks = endBlock - startBlock + 1;
end

% Names of the block files
% blocksToUse = 1:numBlocks;
blocksToUse = startBlock:endBlock;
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

if ~exist('num_voxels', 'var')
    num_voxels = fit_sfa.num_voxels;
end
if ~exist('s', 'var')
    s = fit_sfa.s;
end
if ~exist('w', 'var')
    w = fit_sfa.w;
end
if ~exist('maskToUse', 'var')
    maskToUse = fit_sfa.maskToUse;
end

warning('The code is not designed to save properly for multiple j')
% for bi = 1:length(blocksToUse)
for bi = 1
    
    disp("Loading block " + num2str(blocksToUse(bi)))
    load([PDpath, blockFilenames{bi}], 'g1')
    
    
    g1_block = g1; clearvars g1;

    for ci = 1:size(g1_block, 5) % Go through chunks within the block
        tic
        g1 = squeeze(g1_block(:, :, :, :, ci));
        % for j = ctp
        %     g1{j} = double(g1{j});
        % end
        
        % voxelTimeseriesGUI(g1{3}, tempPDI.^0.5, 'ComplexMode', 'abs')
        
        % Create new variables for experimental g1, with spatial dimensions stacked
        
        g1_exp = reshape(g1, num_voxels, nTau); % Cell array of experimental g1 data with spatial dimensions vectorized/stacked
    
        % Axial component of the blood flow's group velocity -- v_zgp
        [Vz0, tau_V] = findVzPhaseDiff(stackData(g1, PP), PP); % v_zgp [m/s]
        % figure; imagesc(squeeze(max(unstackData(Vz0, PP), [], 1))'); colormap(VzCmap); axis equal; colorbar; clim([-30e-3, 30e-3])
        % volumeViewer(abs(unstackData(Vz0, PP)))
    
        % Mesh method for finding v_tgp0
        % [v_zgp0, v_xgp0, p0, DC0, F0, R20] = InitvUS2DParamsWithMesh(g1adj_stacked_j, Vz0, DCR0_j, FR_j, PP, sigma, tau);
        % [Vx0, R2_Vx0] = InitVx0WithMesh2D(stackData(g1{j}, PP), Vz0, DCR0_j, FR0_j, PP, sigma, tau);
        Vt0 = ones(size(Vz0)).* 5e-3; % TESTING: uniform initial v_xgp guess
        % figure; imagesc(unstackData(Vx0, PP)); axis equal; colorbar
    
        % **** TO DO: create a function that looks at the confidence in the
        % angle-based Vt0, and outputs an updated Vt0 if needed, plus searches
        % for the best p0 ****
    
        % % Adaptively find the tau range to fit over for each pixel, and another
        % % quality mask
        % [tau_decayed_ind, voxel_quality] = findTauDecayed(g1_exp{j}, tau, t1i, fp.absolute_tau_ss_cutoff_s, fp.too_fast_decay_s);
        % % volumeViewer(unstackData(voxel_quality, PP))
        % 
        % % Another mask
        % temp_g1_tau1_mask = squeeze(abs(g1_exp{j}(:, t1i))) > 0.3; % Note: this does not account for the static component
        % % volumeViewer(unstackData(temp_g1_tau1_mask, PP))
        % 
        % temp_g1_tau2_mask = squeeze(abs(g1_exp{j}(:, t1i + 1))) > 0.2; % Note: this does not account for the static component
        % % volumeViewer(unstackData(temp_g1_tau2_mask, PP))
        % 
        % tempMask = and(temp_g1_tau1_mask, temp_g1_tau2_mask);
    
        % Struct for storing parameters of the different g1 models
        ifpv = zeros(num_voxels, 1); % initial fit parameter value matrix
        fpn_SG = {"v_tgp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (single Gaussian PSF model)
        fit_SG = initFitParamStruct(fpn_SG, ifpv);
        fpn_RCA = {"v_xgp", "v_ygp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (RCA-specific PSF model)
        fit_RCA = initFitParamStruct(fpn_RCA, ifpv);
        fpn_C = {"C", "v_zgp", "F", "DC"}; % Fit parameter names (Combined parameter model)
        fit_C = initFitParamStruct(fpn_C, ifpv);
        
        % ---- Use batched solver ---- %
        if ~exist('maskToUseTrueInds', 'var')
            maskToUseTrueInds = fit_sfa.maskToUseTrueInds;
        end
    
        % Single-Gaussian PSF model
        % tic
        % Parameter lower and upper bounds [v_tgp, v_zgp, F, DC, k, a]
        fit_SG.lb = fit_sfa.fit_SG.x; % Initialize most to the superframe-averaged fit results
        fit_SG.ub = fit_sfa.fit_SG.x;
        % Allow DC and v to be free
        fit_SG.lb(:, 4) = fit_sfa.fb.DC(1);    fit_SG.ub(:, 4) = fit_sfa.fb.DC(2); % Allow DC to be free
        fit_SG.lb(:, 1) = fit_sfa.fb.v_tgp(1); fit_SG.ub(:, 1) = fit_sfa.fb.v_tgp(2); % v_tgp
        fit_SG.lb(:, 2) = fit_sfa.fb.v_zgp(1); fit_SG.ub(:, 2) = fit_sfa.fb.v_zgp(2); % v_zgp
        % TEST: allow F to be free
        fit_SG.lb(:, 3) = fit_sfa.fb.F(1);    fit_SG.ub(:, 3) = fit_sfa.fb.F(2);

        fit_SG.xscale = fit_sfa.fit_SG.xscale;
        fit_SG.model = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), PP.k0, sigma_SG, s, w);
        fit_SG.opts   = fit_sfa.fit_SG.opts;
        % fit_SG.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_SG.xscale);
        fit_SG.x0   = fit_sfa.fit_SG.x0; fit_SG.x0(:, 2) = Vz0(maskToUseTrueInds); % Use the same initial values, except for the phase-based Vz0
        if strcmp(perFrameFitter, 'mex')
            [fit_SG.x, fit_SG.cost, ~, fit_SG.conv, st] = fitVusMex('SG', fit_SG.x0, g1_exp(maskToUseTrueInds, :), fit_SG.lb, fit_SG.ub, fit_SG.opts, tau, PP.k0, sigma_SG, s, w);
            fit_SG.R2 = st.R2; fit_SG.R2_adj = st.R2_adj; fit_SG.AIC = st.AIC;
        else
            [fit_SG.x, fit_SG.cost, ~, fit_SG.conv] = fitBatchedLM(fit_SG.model, fit_SG.x0, g1_exp(maskToUseTrueInds, :), fit_SG.lb, fit_SG.ub, fit_SG.opts);
        end
        % [fit_SG.x, fit_SG.cost] = vUS_3D_quad_fitBatched(g1_exp{j}(maskToUseTrueInds,:), tau_decayed_ind(maskToUseTrueInds), Vz0(maskToUseTrueInds), tau, PP.k0, sigma_SG, fit_SG.lb, fit_SG.ub);
        [fit_SG] = storeFitParams(fit_SG, fpn_SG, fit_SG.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        fit_SG.v = sqrt(fit_SG.v_tgp.^2 + fit_SG.v_zgp.^2);
        % toc
    
        % RCA-specific PSF model
        % tic
        fit_RCA.xscale = fit_sfa.fit_RCA.xscale;
        % Parameter lower and upper bounds [v_xgp, v_ygp, v_zgp, F, DC, k, a]
        fit_RCA.lb = fit_sfa.fit_RCA.x; % Initialize most to the superframe-averaged fit results
        fit_RCA.ub = fit_sfa.fit_RCA.x;
        fit_RCA.lb(:, 5) = fit_sfa.fb.DC(1); fit_RCA.ub(:, 5) = fit_sfa.fb.DC(2); % Allow DC to be free
        fit_RCA.lb(:, 1) = fit_sfa.fb.v_xgp(1); fit_RCA.ub(:, 1) = fit_sfa.fb.v_xgp(2); % v_xgp
        fit_RCA.lb(:, 2) = fit_sfa.fb.v_ygp(1); fit_RCA.ub(:, 2) = fit_sfa.fb.v_ygp(2); % v_ygp
        fit_RCA.lb(:, 3) = fit_sfa.fb.v_zgp(1); fit_RCA.ub(:, 3) = fit_sfa.fb.v_zgp(2); % v_zgp
        % TEST: allow F to be free
        fit_RCA.lb(:, 4) = fit_sfa.fb.F(1); fit_RCA.ub(:, 4) = fit_sfa.fb.F(2);

        fit_RCA.model = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), PP.k0, sigma_RCA, s, w);
        fit_RCA.opts = fit_sfa.fit_RCA.opts;
        % fit_RCA.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_RCA.xscale);
        % fit_RCA.x0   = [Vt0(maskToUseTrueInds), Vt0(maskToUseTrueInds), Vz0(maskToUseTrueInds), ones(fit_sfa.nv, 1), zeros(fit_sfa.nv, 1), 2.5*ones(fit_sfa.nv,1 ), 0.7 .*ones(fit_sfa.nv, 1)];
        fit_RCA.x0 = fit_sfa.fit_RCA.x0; fit_RCA.x0(:, 3) = Vz0(maskToUseTrueInds);
        if strcmp(perFrameFitter, 'mex')
            [fit_RCA.x, fit_RCA.cost, ~, fit_RCA.conv, st] = fitVusMex('RCA', fit_RCA.x0, g1_exp(maskToUseTrueInds, :), fit_RCA.lb, fit_RCA.ub, fit_RCA.opts, tau, PP.k0, sigma_RCA, s, w);
            fit_RCA.R2 = st.R2; fit_RCA.R2_adj = st.R2_adj; fit_RCA.AIC = st.AIC;
        else
            [fit_RCA.x, fit_RCA.cost, ~, fit_RCA.conv] = fitBatchedLM(fit_RCA.model, fit_RCA.x0, g1_exp(maskToUseTrueInds, :), fit_RCA.lb, fit_RCA.ub, fit_RCA.opts);
        end
        [fit_RCA] = storeFitParams(fit_RCA, fpn_RCA, fit_RCA.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        fit_RCA.v = sqrt(fit_RCA.v_xgp.^2 + fit_RCA.v_ygp.^2 + fit_RCA.v_zgp.^2);
        % toc
    
        % Combined parameter model
        % Parameter lower and upper bounds [C, v_zgp, F, DC]
        fit_C.lb = fit_sfa.fit_C.x;
        fit_C.ub = fit_sfa.fit_C.x;
        fit_C.lb(:, 4) = fit_sfa.fb.DC(1); fit_C.ub(:, 4) = fit_sfa.fb.DC(2); % Allow DC to be free
        fit_C.lb(:, 1) = fit_sfa.fb.C(1); fit_C.ub(:, 1) = fit_sfa.fb.C(2); % C
        fit_C.lb(:, 2) = fit_sfa.fb.v_zgp(1); fit_C.ub(:, 2) = fit_sfa.fb.v_zgp(2); % v_zgp
        % TEST: allow F to be free
        fit_C.lb(:, 3) = fit_sfa.fb.F(1); fit_C.ub(:, 3) = fit_sfa.fb.F(2);

        % fit_C.x0 = [500*ones(fit_sfa.nv, 1), Vz0(maskToUseTrueInds), ones(fit_sfa.nv, 1), zeros(fit_sfa.nv, 1)];
        fit_C.x0 = fit_sfa.fit_C.x0; fit_C.x0(:, 2) = Vz0(maskToUseTrueInds);
        fit_C.xscale = fit_sfa.fit_C.xscale;  % C in units of 500 (its typical magnitude), v_zgp x10mm/s, F, DC
    
        fit_C.model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), PP.k0);
        % fit_C.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', t1i, 'jacobian', 'analytic', 'xscale', fit_C.xscale);
        fit_C.opts = fit_sfa.fit_C.opts;
        % tic
        if strcmp(perFrameFitter, 'mex')
            [fit_C.x, fit_C.cost, ~, fit_C.conv, st] = fitVusMex('C', fit_C.x0, g1_exp(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts, tau, PP.k0, [], [], []);
            fit_C.R2 = st.R2; fit_C.R2_adj = st.R2_adj; fit_C.AIC = st.AIC;
        else
            [fit_C.x, fit_C.cost, ~, fit_C.conv] = fitBatchedLM(fit_C.model, fit_C.x0, g1_exp(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts);
        end
        [fit_C] = storeFitParams(fit_C, fpn_C, fit_C.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        % toc
           
        % Calculate the fitted g1 curves for each valid pixel
        % g1_model_SG_stacked = zeros(num_voxels, nTau);
        % g1_model_RCA_stacked = zeros(num_voxels, nTau);
        % g1_model_C_stacked = zeros(num_voxels, nTau);
        % 
        % parfor vi = 1:num_voxels % voxel index
        %     if maskToUse(vi) % If the voxel was fitted
        %         x_SG = [fit_SG.v_tgp_stacked(vi), fit_SG.v_zgp_stacked(vi), fit_SG.F_stacked(vi), fit_SG.DC_stacked(vi), fit_SG.k_stacked(vi), fit_SG.a_stacked(vi)];
        %         x_RCA = [fit_RCA.v_xgp_stacked(vi), fit_RCA.v_ygp_stacked(vi), fit_RCA.v_zgp_stacked(vi), fit_RCA.F_stacked(vi), fit_RCA.DC_stacked(vi), fit_RCA.k_stacked(vi), fit_RCA.a_stacked(vi)];
        %         x_C = [fit_C.C_stacked(vi), fit_C.v_zgp_stacked(vi), fit_C.F_stacked(vi), fit_C.DC_stacked(vi)];
        % 
        %         % g1_model(vi, :) = vUS_3D_num_wrapper(x, tau, PP.k0, sigma);
        %         g1_model_SG_stacked(vi, :) = vUS_3D_quad_vec(x_SG, tau, PP.k0, sigma_SG, s, w);
        %         g1_model_RCA_stacked(vi, :) = vUS_3D_quad_RCA_xy_vec(x_RCA, tau, PP.k0, sigma_RCA, s, w);
        %         g1_model_C_stacked(vi, :) = vUS_3D_combined_complex_Jac(x_C, tau, PP.k0);
        % 
        %     end
        % end
        if strcmp(perFrameFitter, 'batched')   % 'mex' already filled R2, R2_adj and AIC above
            [g1_model_SG_stacked, ~] = vUS_3D_quad_batchModel(fit_SG.x .', tau, PP.k0, sigma_SG, s, w);
            [g1_model_RCA_stacked, ~] = vUS_3D_quad_RCA_xy_batchModel(fit_RCA.x .', tau, PP.k0, sigma_RCA, s, w); % Calculates for only the fitted pixels
            [g1_model_C_stacked, ~] = vUS_3D_combined_batchModel(fit_C.x .', tau, PP.k0);
    
            % Calculate fitting quality metrics
            tau_mask = (fit_sfa.t1i:nTau);
            fit_SG.R2 = calcR2(g1_model_SG_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2);
            fit_RCA.R2 = calcR2(g1_model_RCA_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2);
            fit_C.R2 = calcR2(g1_model_C_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2);
        
            fit_SG.R2_adj = calcR2_adj(g1_model_SG_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
            fit_RCA.R2_adj = calcR2_adj(g1_model_RCA_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
            fit_C.R2_adj = calcR2_adj(g1_model_C_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));
        
            fit_SG.AIC = calcAIC(g1_model_SG_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
            fit_RCA.AIC = calcAIC(g1_model_RCA_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
            fit_C.AIC = calcAIC(g1_model_C_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));
        end
    
        % Save fit results
        save([PDpath, 'fit_results_chunk-', num2str((bi - 1)*size(g1_block, 5) + ci)], 'fit_SG', 'fit_RCA', 'fit_C', 'Vz0', 'Vt0', 'bi', 'ci', 'perFrameFitter')
        % voxelTimeseriesGUI({g1, unstackData(g1_model_RCA_stacked, PP)}, fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'jet')
        clearvars fit_SG fit_RCA fit_C g1 g1_exp
        
        toc
    end
end

%% Load and fit A SLIDING WINDOW OF superframe AVERAGE g1, with some parameters constrained by what the superframe average fit suggests
% (NOT CELL VERSION)

% Prompt for parameter user input
% if ~exist('files_to_fit', 'var')
    filesToFitPrompt = {'Start file number', 'End file number', 'Number of superframes in sliding window'};
    filesToFitDefaults = {'0', '', '3'};
    filesToFitUserInput = inputdlg(filesToFitPrompt, 'Input Parameters', 1, filesToFitDefaults);
    startFile = str2double(filesToFitUserInput{1});
    endFile = str2double(filesToFitUserInput{2});
    ws = str2double(filesToFitUserInput{3});
    clearvars filesToFitPrompt filesToFitDefaults filesToFitUserInput
    ensembles_to_fit = startFile:(endFile - ws + 1);
% end
if ~exist('num_voxels', 'var')
    num_voxels = fit_sfa.num_voxels;
end
if ~exist('s', 'var')
    s = fit_sfa.s;
end
if ~exist('w', 'var')
    w = fit_sfa.w;
end
if ~exist('maskToUse', 'var')
    maskToUse = fit_sfa.maskToUse;
end

warning('The code is not designed to save properly for multiple j')
g1_ens = cell(ws, 1); % Empty cell to hold the g1 for each ensemble
for ei = ensembles_to_fit
% for ei = 1
    disp(['==== Processing ensemble #', num2str(ei), ' ===='])
    tic

    % Detect which g1 need to be loaded        
    if isempty(g1_ens{end}) & ~all(cellfun('isempty', g1_ens)) % If we only need to load in the last g1 file of the new ensemble, as the previous ones were loaded from a previous loop iteration
        disp(['Loading file ', num2str(ei + ws - 1)])
        load([PDpath, 'fUSdata-', num2str(ei + ws - 1), '.mat'], 'g1') % Load only the last g1 file needed
        g1_ens{end} = g1;
    else % Otherwise, load every file one by one
        for fi = ei:ei + ws - 1
            disp(['Loading file ', num2str(fi)])
            load([PDpath, 'fUSdata-', num2str(ei), '.mat'], 'g1')
            g1_ens{fi - ei + 1} = g1;
        end
    end
    % if all(cellfun('isempty', g1_ens)) | ~any(cellfun('isempty', g1_ens)) % All cells are empty or all cells are full --> need to load all g1s for that ensemble
    %     for fi = ei:ei + ws - 1
    %         disp(['Loading file', num2str(fi)])
    %         load([PDpath, 'fUSdata-', num2str(ei), '.mat'], 'g1')
    %         g1_ens{fi - ei + 1} = g1;
    %     end
    % elseif isempty(g1_ens{end}) % The only other scenario should be that we only need to load in the last g1 file of the new ensemble, as the previous ones were loaded from a previous loop iteration
    %     disp(['Loading file', num2str(ei + ws - 1)])
    %     load([PDpath, 'fUSdata-', num2str(ei + ws - 1), '.mat'], 'g1') % Load only the last g1 file needed
    %     g1_ens{end} = g1;
    % end
    g1_avg = zeros(size(g1_ens{1}));
    for fi = 1:ws
        g1_avg = 1/ws .* g1_ens{fi};
    end
    % -- ALSO NEED TO UPDATE THE BELOW TO USE g1_ens INSTEAD OF g1 and g1_exp -- %
    
    % for j = ctp
    %     g1{j} = double(g1{j});
    % end
    
    % voxelTimeseriesGUI(g1{3}, tempPDI.^0.5, 'ComplexMode', 'abs')
    
    % Create new variables for experimental g1, with spatial dimensions stacked
    
    g1_exp = reshape(g1_avg, num_voxels, nTau); % Cell array of experimental g1 data with spatial dimensions vectorized/stacked

    % Axial component of the blood flow's group velocity -- v_zgp
    % [Vz0, tau_V] = findVzPhaseDiff(stackData(g1, PP), PP); % v_zgp [m/s]
    [Vz0, tau_V] = findVzPhaseDiff(g1_exp, PP); % v_zgp [m/s]
    % figure; imagesc(squeeze(max(unstackData(Vz0, PP), [], 1))'); colormap(VzCmap); axis equal; colorbar; clim([-30e-3, 30e-3])
    % volumeViewer(abs(unstackData(Vz0, PP)))

    % Mesh method for finding v_tgp0
    % [v_zgp0, v_xgp0, p0, DC0, F0, R20] = InitvUS2DParamsWithMesh(g1adj_stacked_j, Vz0, DCR0_j, FR_j, PP, sigma, tau);
    % [Vx0, R2_Vx0] = InitVx0WithMesh2D(stackData(g1{j}, PP), Vz0, DCR0_j, FR0_j, PP, sigma, tau);
    Vt0 = ones(size(Vz0)).* 5e-3; % TESTING: uniform initial v_xgp guess
    % figure; imagesc(unstackData(Vx0, PP)); axis equal; colorbar

    % **** TO DO: create a function that looks at the confidence in the
    % angle-based Vt0, and outputs an updated Vt0 if needed, plus searches
    % for the best p0 ****

    % % Adaptively find the tau range to fit over for each pixel, and another
    % % quality mask
    % [tau_decayed_ind, voxel_quality] = findTauDecayed(g1_exp{j}, tau, t1i, fp.absolute_tau_ss_cutoff_s, fp.too_fast_decay_s);
    % % volumeViewer(unstackData(voxel_quality, PP))
    % 
    % % Another mask
    % temp_g1_tau1_mask = squeeze(abs(g1_exp{j}(:, t1i))) > 0.3; % Note: this does not account for the static component
    % % volumeViewer(unstackData(temp_g1_tau1_mask, PP))
    % 
    % temp_g1_tau2_mask = squeeze(abs(g1_exp{j}(:, t1i + 1))) > 0.2; % Note: this does not account for the static component
    % % volumeViewer(unstackData(temp_g1_tau2_mask, PP))
    % 
    % tempMask = and(temp_g1_tau1_mask, temp_g1_tau2_mask);

    % Struct for storing parameters of the different g1 models
    ifpv = zeros(num_voxels, 1); % initial fit parameter value matrix
    fpn_SG = {"v_tgp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (single Gaussian PSF model)
    fit_SG = initFitParamStruct(fpn_SG, ifpv);
    fpn_RCA = {"v_xgp", "v_ygp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (RCA-specific PSF model)
    fit_RCA = initFitParamStruct(fpn_RCA, ifpv);
    fpn_C = {"C", "v_zgp", "F", "DC"}; % Fit parameter names (Combined parameter model)
    fit_C = initFitParamStruct(fpn_C, ifpv);
    
    % ---- Use batched solver ---- %
    if ~exist('maskToUseTrueInds', 'var')
        maskToUseTrueInds = fit_sfa.maskToUseTrueInds;
    end

    % Single-Gaussian PSF model
    % tic
    % Parameter lower and upper bounds [v_tgp, v_zgp, F, DC, k, a]
    fit_SG.lb = fit_sfa.fit_SG.x; % Initialize most to the superframe-averaged fit results
    fit_SG.ub = fit_sfa.fit_SG.x;
    % Allow DC and v to be free
    fit_SG.lb(:, 4) = fit_sfa.fb.DC(1);    fit_SG.ub(:, 4) = fit_sfa.fb.DC(2); % Allow DC to be free
    fit_SG.lb(:, 1) = fit_sfa.fb.v_tgp(1); fit_SG.ub(:, 1) = fit_sfa.fb.v_tgp(2); % v_tgp
    fit_SG.lb(:, 2) = fit_sfa.fb.v_zgp(1); fit_SG.ub(:, 2) = fit_sfa.fb.v_zgp(2); % v_zgp

    fit_SG.xscale = fit_sfa.fit_SG.xscale;
    fit_SG.model = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), PP.k0, sigma_SG, s, w);
    fit_SG.opts   = fit_sfa.fit_SG.opts;
    % fit_SG.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_SG.xscale);
    fit_SG.x0   = fit_sfa.fit_SG.x0; fit_SG.x0(:, 2) = Vz0(maskToUseTrueInds);% Use the same initial values, except for the phase-based Vz0
    [fit_SG.x, fit_SG.cost, ~, fit_SG.conv] = fitBatchedLM(fit_SG.model, fit_SG.x0, g1_exp(maskToUseTrueInds, :), fit_SG.lb, fit_SG.ub, fit_SG.opts);    
    % [fit_SG.x, fit_SG.cost] = vUS_3D_quad_fitBatched(g1_exp{j}(maskToUseTrueInds,:), tau_decayed_ind(maskToUseTrueInds), Vz0(maskToUseTrueInds), tau, PP.k0, sigma_SG, fit_SG.lb, fit_SG.ub);
    [fit_SG] = storeFitParams(fit_SG, fpn_SG, fit_SG.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
    fit_SG.v = sqrt(fit_SG.v_tgp.^2 + fit_SG.v_zgp.^2);
    % toc

    % RCA-specific PSF model
    % tic
    fit_RCA.xscale = fit_sfa.fit_RCA.xscale;
    % Parameter lower and upper bounds [v_xgp, v_ygp, v_zgp, F, DC, k, a]
    fit_RCA.lb = fit_sfa.fit_RCA.x; % Initialize most to the superframe-averaged fit results
    fit_RCA.ub = fit_sfa.fit_RCA.x;
    fit_RCA.lb(:, 5) = fit_sfa.fb.DC(1); fit_RCA.ub(:, 5) = fit_sfa.fb.DC(2); % Allow DC to be free
    fit_RCA.lb(:, 1) = fit_sfa.fb.v_xgp(1); fit_RCA.ub(:, 1) = fit_sfa.fb.v_xgp(2); % v_xgp
    fit_RCA.lb(:, 2) = fit_sfa.fb.v_ygp(1); fit_RCA.ub(:, 2) = fit_sfa.fb.v_ygp(2); % v_ygp
    fit_RCA.lb(:, 3) = fit_sfa.fb.v_zgp(1); fit_RCA.ub(:, 3) = fit_sfa.fb.v_zgp(2); % v_zgp

    fit_RCA.model = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), PP.k0, sigma_RCA, s, w);
    fit_RCA.opts = fit_sfa.fit_RCA.opts;
    % fit_RCA.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_RCA.xscale);
    % fit_RCA.x0   = [Vt0(maskToUseTrueInds), Vt0(maskToUseTrueInds), Vz0(maskToUseTrueInds), ones(fit_sfa.nv, 1), zeros(fit_sfa.nv, 1), 2.5*ones(fit_sfa.nv,1 ), 0.7 .*ones(fit_sfa.nv, 1)];
    fit_RCA.x0 = fit_sfa.fit_RCA.x0; fit_RCA.x0(:, 3) = Vz0(maskToUseTrueInds);
    [fit_RCA.x, fit_RCA.cost, ~, fit_RCA.conv] = fitBatchedLM(fit_RCA.model, fit_RCA.x0, g1_exp(maskToUseTrueInds, :), fit_RCA.lb, fit_RCA.ub, fit_RCA.opts);
    [fit_RCA] = storeFitParams(fit_RCA, fpn_RCA, fit_RCA.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
    fit_RCA.v = sqrt(fit_RCA.v_xgp.^2 + fit_RCA.v_ygp.^2 + fit_RCA.v_zgp.^2);
    % toc

    % Combined parameter model
    % Parameter lower and upper bounds [C, v_zgp, F, DC]
    fit_C.lb = fit_sfa.fit_C.x;
    fit_C.ub = fit_sfa.fit_C.x;
    fit_C.lb(:, 4) = fit_sfa.fb.DC(1); fit_C.ub(:, 4) = fit_sfa.fb.DC(2); % Allow DC to be free
    fit_C.lb(:, 1) = fit_sfa.fb.C(1); fit_C.ub(:, 1) = fit_sfa.fb.C(2); % C
    fit_C.lb(:, 2) = fit_sfa.fb.v_zgp(1); fit_C.ub(:, 2) = fit_sfa.fb.v_zgp(2); % v_zgp

    % fit_C.x0 = [500*ones(fit_sfa.nv, 1), Vz0(maskToUseTrueInds), ones(fit_sfa.nv, 1), zeros(fit_sfa.nv, 1)];
    fit_C.x0 = fit_sfa.fit_C.x0; fit_C.x0(:, 2) = Vz0(maskToUseTrueInds);
    fit_C.xscale = fit_sfa.fit_C.xscale;  % C in units of 500 (its typical magnitude), v_zgp x10mm/s, F, DC

    fit_C.model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), PP.k0);
    % fit_C.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', t1i, 'jacobian', 'analytic', 'xscale', fit_C.xscale);
    fit_C.opts = fit_sfa.fit_C.opts;
    % tic
    [fit_C.x, fit_C.cost, ~, fit_C.conv] = fitBatchedLM(fit_C.model, fit_C.x0, g1_exp(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts);
    [fit_C] = storeFitParams(fit_C, fpn_C, fit_C.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
    % toc
       
    % Calculate the fitted g1 curves for each valid pixel
    % g1_model_SG_stacked = zeros(num_voxels, nTau);
    % g1_model_RCA_stacked = zeros(num_voxels, nTau);
    % g1_model_C_stacked = zeros(num_voxels, nTau);
    % 
    % parfor vi = 1:num_voxels % voxel index
    %     if maskToUse(vi) % If the voxel was fitted
    %         x_SG = [fit_SG.v_tgp_stacked(vi), fit_SG.v_zgp_stacked(vi), fit_SG.F_stacked(vi), fit_SG.DC_stacked(vi), fit_SG.k_stacked(vi), fit_SG.a_stacked(vi)];
    %         x_RCA = [fit_RCA.v_xgp_stacked(vi), fit_RCA.v_ygp_stacked(vi), fit_RCA.v_zgp_stacked(vi), fit_RCA.F_stacked(vi), fit_RCA.DC_stacked(vi), fit_RCA.k_stacked(vi), fit_RCA.a_stacked(vi)];
    %         x_C = [fit_C.C_stacked(vi), fit_C.v_zgp_stacked(vi), fit_C.F_stacked(vi), fit_C.DC_stacked(vi)];
    % 
    %         % g1_model(vi, :) = vUS_3D_num_wrapper(x, tau, PP.k0, sigma);
    %         g1_model_SG_stacked(vi, :) = vUS_3D_quad_vec(x_SG, tau, PP.k0, sigma_SG, s, w);
    %         g1_model_RCA_stacked(vi, :) = vUS_3D_quad_RCA_xy_vec(x_RCA, tau, PP.k0, sigma_RCA, s, w);
    %         g1_model_C_stacked(vi, :) = vUS_3D_combined_complex_Jac(x_C, tau, PP.k0);
    % 
    %     end
    % end
    [g1_model_SG_stacked, ~] = vUS_3D_quad_batchModel(fit_SG.x .', tau, PP.k0, sigma_SG, s, w);
    [g1_model_RCA_stacked, ~] = vUS_3D_quad_RCA_xy_batchModel(fit_RCA.x .', tau, PP.k0, sigma_RCA, s, w); % Calculates for only the fitted pixels
    [g1_model_C_stacked, ~] = vUS_3D_combined_batchModel(fit_C.x .', tau, PP.k0);

    % Calculate fitting quality metrics
    tau_mask = (fit_sfa.t1i:nTau);
    fit_SG.R2 = calcR2(g1_model_SG_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2);
    fit_RCA.R2 = calcR2(g1_model_RCA_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2);
    fit_C.R2 = calcR2(g1_model_C_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2);
    
    fit_SG.R2_adj = calcR2_adj(g1_model_SG_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
    fit_RCA.R2_adj = calcR2_adj(g1_model_RCA_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
    fit_C.R2_adj = calcR2_adj(g1_model_C_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));
    
    fit_SG.AIC = calcAIC(g1_model_SG_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
    fit_RCA.AIC = calcAIC(g1_model_RCA_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
    fit_C.AIC = calcAIC(g1_model_C_stacked(tau_mask, :).', g1_exp(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));

    % Save fit results
    save([PDpath, 'fit_results-', num2str(ei)], 'fit_SG', 'fit_RCA', 'fit_C', 'Vz0', 'Vt0')
    % voxelTimeseriesGUI({g1, unstackData(g1_model_RCA_stacked, PP)}, fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'jet')
    clearvars fit_SG fit_RCA fit_C g1 g1_avg g1_exp
    
    % g1_ens{1} = {}; % Clear the first cell
    g1_ens(1:end-1) = g1_ens(2:end); % Shift all the g1s to the left
    g1_ens{end} = {}; % Clear the last cell
    
    toc
end

%% Load and fit each individual superframe, with some parameters constrained by what the superframe average fit suggests
% (CELL VERSION)

% Prompt for parameter user input
if ~exist('files_to_fit', 'var')
    filesToFitPrompt = {'Start file number', 'End file number'};
    filesToFitDefaults = {'1', ''};
    filesToFitUserInput = inputdlg(filesToFitPrompt, 'Input Parameters', 1, filesToFitDefaults);
    startFile = str2double(filesToFitUserInput{1});
    endFile = str2double(filesToFitUserInput{2});
    clearvars filesToFitPrompt filesToFitDefaults filesToFitUserInput
    files_to_fit = startFile:endFile;
end
if ~exist('num_voxels', 'var')
    num_voxels = fit_sfa.num_voxels;
end
if ~exist('s', 'var')
    s = fit_sfa.s;
end
if ~exist('w', 'var')
    w = fit_sfa.w;
end
if ~exist('maskToUse', 'var')
    maskToUse = fit_sfa.maskToUse;
end

warning('The code is not designed to save properly for multiple j')
for fi = files_to_fit
% for fi = 2:endFile
% for fi = endFile:-1:startFile
% for fi = 1
    disp(fi)
    tic
    % Choose and load the g1 superframe average: g1_avg.mat file (from calc_g1_avg.m)
    load([PDpath, 'fUSdata-', num2str(fi), '.mat'], 'g1')
    
    % for j = ctp
    %     g1{j} = double(g1{j});
    % end
    
    % voxelTimeseriesGUI(g1{3}, tempPDI.^0.5, 'ComplexMode', 'abs')
    
    % Create new variables for experimental g1, with spatial dimensions stacked
    
    g1_exp = cell(size(g1)); % Cell array of experimental g1 data with spatial dimensions vectorized/stacked
    % for j = ctp
    for j = 3
        g1_exp{j} = reshape(g1{j}, num_voxels, nTau);
    end
    
    % ---- Loop through directional components and go through the fitting process ---- %
    % for j = ctp
    % for j = 1:2 % Fit only negative and positive frequencies (down and up flows)
    for j = 3
        
        % Axial component of the blood flow's group velocity -- v_zgp
        [Vz0, tau_V] = findVzPhaseDiff(stackData(g1{j}, PP), PP); % v_zgp [m/s]
        % figure; imagesc(squeeze(max(unstackData(Vz0, PP), [], 1))'); colormap(VzCmap); axis equal; colorbar; clim([-30e-3, 30e-3])
        % volumeViewer(abs(unstackData(Vz0, PP)))
    
        % Mesh method for finding v_tgp0
        % [v_zgp0, v_xgp0, p0, DC0, F0, R20] = InitvUS2DParamsWithMesh(g1adj_stacked_j, Vz0, DCR0_j, FR_j, PP, sigma, tau);
        % [Vx0, R2_Vx0] = InitVx0WithMesh2D(stackData(g1{j}, PP), Vz0, DCR0_j, FR0_j, PP, sigma, tau);
        Vt0 = ones(size(Vz0)).* 5e-3; % TESTING: uniform initial v_xgp guess
        % figure; imagesc(unstackData(Vx0, PP)); axis equal; colorbar
    
        % **** TO DO: create a function that looks at the confidence in the
        % angle-based Vt0, and outputs an updated Vt0 if needed, plus searches
        % for the best p0 ****
    
        % % Adaptively find the tau range to fit over for each pixel, and another
        % % quality mask
        % [tau_decayed_ind, voxel_quality] = findTauDecayed(g1_exp{j}, tau, t1i, fp.absolute_tau_ss_cutoff_s, fp.too_fast_decay_s);
        % % volumeViewer(unstackData(voxel_quality, PP))
        % 
        % % Another mask
        % temp_g1_tau1_mask = squeeze(abs(g1_exp{j}(:, t1i))) > 0.3; % Note: this does not account for the static component
        % % volumeViewer(unstackData(temp_g1_tau1_mask, PP))
        % 
        % temp_g1_tau2_mask = squeeze(abs(g1_exp{j}(:, t1i + 1))) > 0.2; % Note: this does not account for the static component
        % % volumeViewer(unstackData(temp_g1_tau2_mask, PP))
        % 
        % tempMask = and(temp_g1_tau1_mask, temp_g1_tau2_mask);
    
        % Struct for storing parameters of the different g1 models
        ifpv = zeros(num_voxels, 1); % initial fit parameter value matrix
        fpn_SG = {"v_tgp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (single Gaussian PSF model)
        fit_SG = initFitParamStruct(fpn_SG, ifpv);
        fpn_RCA = {"v_xgp", "v_ygp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (RCA-specific PSF model)
        fit_RCA = initFitParamStruct(fpn_RCA, ifpv);
        fpn_C = {"C", "v_zgp", "F", "DC"}; % Fit parameter names (Combined parameter model)
        fit_C = initFitParamStruct(fpn_C, ifpv);
        
        % ---- Use batched solver ---- %
        if ~exist('maskToUseTrueInds', 'var')
            maskToUseTrueInds = fit_sfa.maskToUseTrueInds;
        end

        % Single-Gaussian PSF model
        % tic
        % Parameter lower and upper bounds [v_tgp, v_zgp, F, DC, k, a]
        fit_SG.lb = fit_sfa.fit_SG.x; % Initialize most to the superframe-averaged fit results
        fit_SG.ub = fit_sfa.fit_SG.x;
        % Allow DC and v to be free
        fit_SG.lb(:, 4) = fit_sfa.fb.DC(1);    fit_SG.ub(:, 4) = fit_sfa.fb.DC(2); % Allow DC to be free
        fit_SG.lb(:, 1) = fit_sfa.fb.v_tgp(1); fit_SG.ub(:, 1) = fit_sfa.fb.v_tgp(2); % v_tgp
        fit_SG.lb(:, 2) = fit_sfa.fb.v_zgp(1); fit_SG.ub(:, 2) = fit_sfa.fb.v_zgp(2); % v_zgp

        fit_SG.xscale = fit_sfa.fit_SG.xscale;
        fit_SG.model = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), PP.k0, sigma_SG, s, w);
        fit_SG.opts   = fit_sfa.fit_SG.opts;
        % fit_SG.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_SG.xscale);
        fit_SG.x0   = fit_sfa.fit_SG.x0; fit_SG.x0(:, 2) = Vz0(maskToUseTrueInds);% Use the same initial values, except for the phase-based Vz0
        [fit_SG.x, fit_SG.cost, ~, fit_SG.conv] = fitBatchedLM(fit_SG.model, fit_SG.x0, g1_exp{j}(maskToUseTrueInds, :), fit_SG.lb, fit_SG.ub, fit_SG.opts);    
        % [fit_SG.x, fit_SG.cost] = vUS_3D_quad_fitBatched(g1_exp{j}(maskToUseTrueInds,:), tau_decayed_ind(maskToUseTrueInds), Vz0(maskToUseTrueInds), tau, PP.k0, sigma_SG, fit_SG.lb, fit_SG.ub);
        [fit_SG] = storeFitParams(fit_SG, fpn_SG, fit_SG.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        fit_SG.v = sqrt(fit_SG.v_tgp.^2 + fit_SG.v_zgp.^2);
        % toc
    
        % RCA-specific PSF model
        % tic
        fit_RCA.xscale = fit_sfa.fit_RCA.xscale;
        % Parameter lower and upper bounds [v_xgp, v_ygp, v_zgp, F, DC, k, a]
        fit_RCA.lb = fit_sfa.fit_RCA.x; % Initialize most to the superframe-averaged fit results
        fit_RCA.ub = fit_sfa.fit_RCA.x;
        fit_RCA.lb(:, 5) = fit_sfa.fb.DC(1); fit_RCA.ub(:, 5) = fit_sfa.fb.DC(2); % Allow DC to be free
        fit_RCA.lb(:, 1) = fit_sfa.fb.v_xgp(1); fit_RCA.ub(:, 1) = fit_sfa.fb.v_xgp(2); % v_xgp
        fit_RCA.lb(:, 2) = fit_sfa.fb.v_ygp(1); fit_RCA.ub(:, 2) = fit_sfa.fb.v_ygp(2); % v_ygp
        fit_RCA.lb(:, 3) = fit_sfa.fb.v_zgp(1); fit_RCA.ub(:, 3) = fit_sfa.fb.v_zgp(2); % v_zgp

        fit_RCA.model = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), PP.k0, sigma_RCA, s, w);
        fit_RCA.opts = fit_sfa.fit_RCA.opts;
        % fit_RCA.opts   = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_RCA.xscale);
        % fit_RCA.x0   = [Vt0(maskToUseTrueInds), Vt0(maskToUseTrueInds), Vz0(maskToUseTrueInds), ones(fit_sfa.nv, 1), zeros(fit_sfa.nv, 1), 2.5*ones(fit_sfa.nv,1 ), 0.7 .*ones(fit_sfa.nv, 1)];
        fit_RCA.x0 = fit_sfa.fit_RCA.x0; fit_RCA.x0(:, 3) = Vz0(maskToUseTrueInds);
        [fit_RCA.x, fit_RCA.cost, ~, fit_RCA.conv] = fitBatchedLM(fit_RCA.model, fit_RCA.x0, g1_exp{j}(maskToUseTrueInds, :), fit_RCA.lb, fit_RCA.ub, fit_RCA.opts);
        [fit_RCA] = storeFitParams(fit_RCA, fpn_RCA, fit_RCA.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        fit_RCA.v = sqrt(fit_RCA.v_xgp.^2 + fit_RCA.v_ygp.^2 + fit_RCA.v_zgp.^2);
        % toc
    
        % Combined parameter model
        % Parameter lower and upper bounds [C, v_zgp, F, DC]
        fit_C.lb = fit_sfa.fit_C.x;
        fit_C.ub = fit_sfa.fit_C.x;
        fit_C.lb(:, 4) = fit_sfa.fb.DC(1); fit_C.ub(:, 4) = fit_sfa.fb.DC(2); % Allow DC to be free
        fit_C.lb(:, 1) = fit_sfa.fb.C(1); fit_C.ub(:, 1) = fit_sfa.fb.C(2); % C
        fit_C.lb(:, 2) = fit_sfa.fb.v_zgp(1); fit_C.ub(:, 2) = fit_sfa.fb.v_zgp(2); % v_zgp

        % fit_C.x0 = [500*ones(fit_sfa.nv, 1), Vz0(maskToUseTrueInds), ones(fit_sfa.nv, 1), zeros(fit_sfa.nv, 1)];
        fit_C.x0 = fit_sfa.fit_C.x0; fit_C.x0(:, 2) = Vz0(maskToUseTrueInds);
        fit_C.xscale = fit_sfa.fit_C.xscale;  % C in units of 500 (its typical magnitude), v_zgp x10mm/s, F, DC
    
        fit_C.model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), PP.k0);
        % fit_C.opts = struct('window', tau_decayed_ind(maskToUseTrueInds), 't1i', t1i, 'jacobian', 'analytic', 'xscale', fit_C.xscale);
        fit_C.opts = fit_sfa.fit_C.opts;
        % tic
        [fit_C.x, fit_C.cost, ~, fit_C.conv] = fitBatchedLM(fit_C.model, fit_C.x0, g1_exp{j}(maskToUseTrueInds, :), fit_C.lb, fit_C.ub, fit_C.opts);
        [fit_C] = storeFitParams(fit_C, fpn_C, fit_C.x, maskToUseTrueInds, PP); % Store/parse fitted parameters
        % toc
       
    end
    % Calculate the fitted g1 curves for each valid pixel
    % g1_model_SG_stacked = zeros(num_voxels, nTau);
    % g1_model_RCA_stacked = zeros(num_voxels, nTau);
    % g1_model_C_stacked = zeros(num_voxels, nTau);
    % 
    % parfor vi = 1:num_voxels % voxel index
    %     if maskToUse(vi) % If the voxel was fitted
    %         x_SG = [fit_SG.v_tgp_stacked(vi), fit_SG.v_zgp_stacked(vi), fit_SG.F_stacked(vi), fit_SG.DC_stacked(vi), fit_SG.k_stacked(vi), fit_SG.a_stacked(vi)];
    %         x_RCA = [fit_RCA.v_xgp_stacked(vi), fit_RCA.v_ygp_stacked(vi), fit_RCA.v_zgp_stacked(vi), fit_RCA.F_stacked(vi), fit_RCA.DC_stacked(vi), fit_RCA.k_stacked(vi), fit_RCA.a_stacked(vi)];
    %         x_C = [fit_C.C_stacked(vi), fit_C.v_zgp_stacked(vi), fit_C.F_stacked(vi), fit_C.DC_stacked(vi)];
    % 
    %         % g1_model(vi, :) = vUS_3D_num_wrapper(x, tau, PP.k0, sigma);
    %         g1_model_SG_stacked(vi, :) = vUS_3D_quad_vec(x_SG, tau, PP.k0, sigma_SG, s, w);
    %         g1_model_RCA_stacked(vi, :) = vUS_3D_quad_RCA_xy_vec(x_RCA, tau, PP.k0, sigma_RCA, s, w);
    %         g1_model_C_stacked(vi, :) = vUS_3D_combined_complex_Jac(x_C, tau, PP.k0);
    % 
    %     end
    % end
    [g1_model_SG_stacked, ~] = vUS_3D_quad_batchModel(fit_SG.x .', tau, PP.k0, sigma_SG, s, w);
    [g1_model_RCA_stacked, ~] = vUS_3D_quad_RCA_xy_batchModel(fit_RCA.x .', tau, PP.k0, sigma_RCA, s, w); % Calculates for only the fitted pixels
    [g1_model_C_stacked, ~] = vUS_3D_combined_batchModel(fit_C.x .', tau, PP.k0);

    % Calculate fitting quality metrics
    tau_mask = (fit_sfa.t1i:nTau);
    fit_SG.R2 = calcR2(g1_model_SG_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2);
    fit_RCA.R2 = calcR2(g1_model_RCA_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2);
    fit_C.R2 = calcR2(g1_model_C_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2);
    
    fit_SG.R2_adj = calcR2_adj(g1_model_SG_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
    fit_RCA.R2_adj = calcR2_adj(g1_model_RCA_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
    fit_C.R2_adj = calcR2_adj(g1_model_C_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));
    
    fit_SG.AIC = calcAIC(g1_model_SG_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
    fit_RCA.AIC = calcAIC(g1_model_RCA_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
    fit_C.AIC = calcAIC(g1_model_C_stacked(tau_mask, :).', g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));

    % Save fit results
    save([PDpath, 'fit_results-', num2str(fi)], 'fit_SG', 'fit_RCA', 'fit_C', 'Vz0', 'Vt0')
    % voxelTimeseriesGUI({g1{3}, unstackData(g1_model_RCA_stacked, PP)}, fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'jet')
    clearvars fit_SG fit_RCA fit_C g1 g1_exp
    
    toc
end

%% Visualize total fitted speed
fit_SG.v = sqrt(fit_SG.v_tgp.^2 + fit_SG.v_zgp.^2);
fit_RCA.v = sqrt(fit_RCA.v_xgp.^2 + fit_RCA.v_ygp.^2 + fit_RCA.v_zgp.^2);
% fit_RCA.v = sqrt(fit_RCA.v_xgp.^2 + fit_RCA.v_ygp.^2 + fit_RCA.v_zgp.^2);

% v = sqrt(v_tgp.^2 + v_zgp.^2);
figure; imagesc(squeeze(max(fit_SG.v, [], 1))); clim([0, min(prctile(fit_SG.v(fit_SG.v>0), 99, 'all'), 40e-3)]); colormap turbo; axis equal; axis tight; colorbar
figure; imagesc(squeeze(max(fit_RCA.v, [], 1))); clim([0, min(prctile(fit_RCA.v(fit_RCA.v>0), 99, 'all'), 40e-3)]); colormap turbo; axis equal; axis tight; colorbar
% figure; imagesc(unstackData(sqrt(Vx0.^2 + Vz0.^2), PP)); clim([0, 0.04]); colormap turbo; axis equal; colorbar

%% Calculate the fitted g1 curves for each valid pixel
% tic
% g1_model_SG_stacked = zeros(num_voxels, nTau);
% g1_model_RCA_stacked = zeros(num_voxels, nTau);
% g1_model_C_stacked = zeros(num_voxels, nTau);
% 
% % for vi = 1:num_voxels % voxel index
% parfor vi = 1:num_voxels % voxel index
%     if maskToUse(vi) % If the voxel was fitted
%         % disp(vi)
%         x_SG = [fit_SG.v_tgp_stacked(vi), fit_SG.v_zgp_stacked(vi), fit_SG.F_stacked(vi), fit_SG.DC_stacked(vi), fit_SG.k_stacked(vi), fit_SG.a_stacked(vi)];
%         x_RCA = [fit_RCA.v_xgp_stacked(vi), fit_RCA.v_ygp_stacked(vi), fit_RCA.v_zgp_stacked(vi), fit_RCA.F_stacked(vi), fit_RCA.DC_stacked(vi), fit_RCA.k_stacked(vi), fit_RCA.a_stacked(vi)];
%         x_C = [fit_C.C_stacked(vi), fit_C.v_zgp_stacked(vi), fit_C.F_stacked(vi), fit_C.DC_stacked(vi)];
% 
%         % g1_model(vi, :) = vUS_3D_num_wrapper(x, tau, PP.k0, sigma);
%         g1_model_SG_stacked(vi, :) = vUS_3D_quad_vec(x_SG, tau, PP.k0, sigma_SG, s, w);
%         g1_model_RCA_stacked(vi, :) = vUS_3D_quad_RCA_xy_vec(x_RCA, tau, PP.k0, sigma_RCA, s, w);
%         g1_model_C_stacked(vi, :) = vUS_3D_combined_complex_Jac(x_C, tau, PP.k0);
% 
%     end
% end
% 
% g1_model_SG = unstackData(g1_model_SG_stacked, PP);
% g1_model_RCA = unstackData(g1_model_RCA_stacked, PP);
% g1_model_C = unstackData(g1_model_C_stacked, PP);
% toc

% voxelTimeseriesGUI({g1{3}, g1_model_SG, g1_model_RCA, g1_model_C}, sqrt(fit_sfa.fit_RCA.v_xgp.^2 + fit_sfa.fit_RCA.v_ygp.^2 + fit_sfa.fit_RCA.v_zgp.^2), 'ComplexMode', 'abs', 'Colormap', 'turbo')

%% Calculate fitting quality metrics
tau_mask = (t1i:nTau);
fit_SG.R2 = calcR2(g1_model_SG_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2);
fit_RCA.R2 = calcR2(g1_model_RCA_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2);
fit_C.R2 = calcR2(g1_model_C_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2);

fit_SG.R2_adj = calcR2_adj(g1_model_SG_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
fit_RCA.R2_adj = calcR2_adj(g1_model_RCA_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
fit_C.R2_adj = calcR2_adj(g1_model_C_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));

fit_SG.AIC = calcAIC(g1_model_SG_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_SG));
fit_RCA.AIC = calcAIC(g1_model_RCA_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_RCA));
fit_C.AIC = calcAIC(g1_model_C_stacked(maskToUseTrueInds, tau_mask), g1_exp{3}(maskToUseTrueInds, tau_mask), 2, numel(fpn_C));

%% Visualize the experimental vs. fitted g1
voxelTimeseriesGUI({g1{3}, g1_model_SG}, fit_SG.v, 'DataNames', {'Data', 'Fit'}, 'ComplexMode', 'abs', 'Colormap', 'turbo')
voxelTimeseriesGUI({g1{3}, g1_model_RCA}, fit_RCA.v, 'DataNames', {'Data', 'Fit'}, 'ComplexMode', 'abs', 'Colormap', 'turbo')
voxelTimeseriesGUI({g1{3}, g1_model_C}, fit_C.C, 'DataNames', {'Data', 'Fit'}, 'ComplexMode', 'abs', 'Colormap', 'turbo')

%% Histograms of R^2 and adjusted R^2
figure; hold on
fa = 0.4; ea = 0.1; nm = 'probability';
histogram(fit_SG.R2, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
histogram(fit_RCA.R2, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
histogram(fit_C.R2, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Combined', 'Location', 'northwest')
xlabel("R^2"); ylabel("Probability")
title("R^2")
xlim([-2, 1])

figure; hold on
fa = 0.4; ea = 0.1;
histogram(fit_SG.R2_adj, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
histogram(fit_RCA.R2_adj, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
histogram(fit_C.R2_adj, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Combined', 'Location', 'northwest')
xlabel("R^2"); ylabel("Probability")
title("Adjusted R^2")
xlim([-2, 1])

% % g1 average version
% figure; hold on
% fa = 0.4; ea = 0.1; nm = 'probability';
% histogram(fit_sfa.fit_SG.R2, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
% histogram(fit_sfa.fit_RCA.R2, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
% histogram(fit_sfa.fit_C.R2, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
% hold off
% legend('Single Gaussian', 'RCA', 'Combined', 'Location', 'northwest')
% xlabel("R^2"); ylabel("Probability")
% title("R^2")
% xlim([-2, 1])
% 
% figure; hold on
% fa = 0.4; ea = 0.1;
% histogram(fit_sfa.fit_SG.R2_adj, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
% histogram(fit_sfa.fit_RCA.R2_adj, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
% histogram(fit_sfa.fit_C.R2_adj, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', 0.1', 'Normalization', nm)
% hold off
% legend('Single Gaussian', 'RCA', 'Combined', 'Location', 'northwest')
% xlabel("R^2"); ylabel("Probability")
% title("Adjusted R^2")
% xlim([-2, 1])

%% Histograms of AIC
figure; hold on
fa = 0.4; ea = 0.1;
bw = 1;
histogram(fit_SG.AIC, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw, 'Normalization', nm)
histogram(fit_RCA.AIC, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw, 'Normalization', nm)
histogram(fit_C.AIC, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw, 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Combined', 'Location', 'northeast')
xlabel("AIC"); ylabel("Probability")
title("AIC")

dAIC = fit_RCA.AIC - fit_C.AIC;
figure; histogram(dAIC, 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw, 'Normalization', nm)
xlabel("ΔAIC"); ylabel("Probability")
title("ΔAIC = AIC_{RCA} - AIC_{C}")
xline(0, 'r--', 'LineWidth', 2)
sum(dAIC < 0)/sum(maskToUse)

%% Visualize the histograms of fitted parameters
fa = 0.4; ea = 0.1; nm = 'probability';
fs = 20;
% v_zgp
figure; hold on
bw_vzgp = 1e-3;
histogram(fit_SG.v_zgp_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_vzgp, 'Normalization', nm)
histogram(fit_RCA.v_zgp_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_vzgp, 'Normalization', nm)
histogram(fit_C.v_zgp_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_vzgp, 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Combined', 'Location', 'northwest')
xlabel("v_{zgp}"); ylabel("Probability")
title("v_{zgp}")
fontsize(fs, 'points')
% xlim([-2, 1])

% v_transverse_gp
figure; hold on
bw_vtgp = 1e-3;
histogram(fit_SG.v_tgp_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_vtgp, 'Normalization', nm)
histogram(sqrt(fit_RCA.v_xgp_stacked(maskToUseTrueInds).^2 + fit_RCA.v_ygp_stacked(maskToUseTrueInds).^2), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_vtgp, 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Location', 'northeast')
xlabel("v_{tgp}"); ylabel("Probability")
title("v_{tgp}")
fontsize(fs, 'points')
% xlim([-2, 1])

% C
figure; hold on
bw_C = 1e-3;
% histogram(fit_C.C_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_C, 'Normalization', nm)
histogram(fit_C.C_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_C, 'Normalization', nm)
hold off
legend('Combined', 'Location', 'northeast')
xlabel("C"); ylabel("Probability")
title("C")
fontsize(fs, 'points')
% xlim([-2, 1])

% a
figure; hold on
bw_a = 1e-3;
histogram(fit_SG.a_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_a, 'Normalization', nm)
histogram(fit_RCA.a_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_a, 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Location', 'northwest')
xlabel("a"); ylabel("Probability")
title("a")
fontsize(fs, 'points')

% k
figure; hold on
bw_k = 1e-2;
histogram(fit_SG.k_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_k, 'Normalization', nm)
histogram(fit_RCA.k_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_k, 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Location', 'northeast')
xlabel("k"); ylabel("Probability")
title("k")
fontsize(fs, 'points')

% F
figure; hold on
bw_F = 1e-2;
histogram(fit_SG.F_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_F, 'Normalization', nm)
histogram(fit_RCA.F_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_F, 'Normalization', nm)
histogram(fit_C.F_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_F, 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Combined', 'Location', 'northeast')
xlabel("F"); ylabel("Probability")
title("F")
xlim([0, 1])
fontsize(fs, 'points')

% DC
figure; hold on
bw_DC = 1e-2;
histogram(fit_SG.DC_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_DC, 'Normalization', nm)
histogram(fit_RCA.DC_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_DC, 'Normalization', nm)
histogram(fit_C.DC_stacked(maskToUseTrueInds), 'FaceAlpha', fa, 'EdgeAlpha', ea, 'BinWidth', bw_DC, 'Normalization', nm)
hold off
legend('Single Gaussian', 'RCA', 'Combined', 'Location', 'northeast')
xlabel("DC"); ylabel("Probability")
title("DC")
xlim([0, 1])
fontsize(fs, 'points')

%% Helper functions

% Plot the vUS fit at one point (z, x) against the experimental data. Do
% up, down, all flow directions separately
function plotg1pt(z, x, useF, useDC, tau, sigma, k0, g1exp, vUS, p, varargin)
    if nargin > 10
        F = varargin{1};
        if nargin > 11
            DC = varargin{2};
            X = paramsToX(z, x, useF, useDC, vUS, p, F, DC);
        else
            X = paramsToX(z, x, useF, useDC, vUS, p, F);
        end
    end
    
    testg1 = g1vUS2D_vec(X, tau(2:end), sigma, k0, useF, useDC);
    % figure; plot(squeeze(g1exp(z, x, :))); hold on; plot(testg1); hold off
    figure; plot(tau, squeeze(abs(g1exp(z, x, :))), '-x', 'LineWidth', 2); hold on; plot(tau(2:end), abs(testg1), '-o', 'LineWidth', 2); hold off; ylabel('|g1|'); xlabel('Time lag [s]'); legend('Data', 'Fit')
    % testspeed = sqrt(sum(X(1:2).^2))
    
end

% Convert fitted params into a vector X
%   Optional inputs: F, DC
function X = paramsToX(z, x, useF, useDC, vUS, p, varargin)
    if nargin > 6
        F = varargin{1};
        if nargin > 7
            DC = varargin{2};
        end
    end

    if useF
        if useDC
            % error('Have not added this in the code yet')
            X = [squeeze(vUS(z, x, :)); p(z, x); F(z, x); DC(z, x)];
        else
            X = [squeeze(vUS(z, x, :)); p(z, x); F(z, x)];
        end
    else
        X = [squeeze(vUS(z, x, :)); p(z, x)];
    end
end