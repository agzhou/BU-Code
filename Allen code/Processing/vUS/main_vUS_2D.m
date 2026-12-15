%% Description:
%   Calculate flow velocity from volumetricfUS data using the vUS method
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
% sigma = [42.8163, 52.2913].*1e-6; % Field-based sigma values (x, z) [m]
% for the L22-14v probe at 15.625 MHz and 5 angles from -6 to 6 deg, using |PSF|
sigma = [29.564, 49.084].*1e-6; % Field-based sigma values (x, z) [m] for the
% L22-14v probe at 15.625 MHz and 5 angles from -6 to 6 deg, using the complex PSF

xDim = 2; % Dimension of the data corresponding to x (lateral direction)
zDim = 1; % Dimension of the data corresponding to z (axial direction)
fDim = 3; % Dimension of the data corresponding to frequency (or time)

if ~exist('ctp', 'var')
    ctp = 1:3; % Indices of which frequency Components To Process (typically [1, 2, 3]: negative, positive, all)
    ctp_labels = {"Down flows", "Up flows", "All flows"};
end

% Load Jianbo's colormaps
[VzCmap, VzCmapDn, VzCmapUp, pdiCmapUp, PhtmCmap] = Colormaps_fUS;


%% Create a struct for all the relevant processing parameters
dimensionality = 2; % 2D data
% frameRate = P.frameRate;
[frameRate] = checkFrameRate(P); % Check the frame rate
wl = P.wl;
k0 = 2*pi/wl;
PP = createStruct(xp, zp, nf, nTau, xDim, zDim, fDim, dimensionality, frameRate, wl, k0); % Processing Parameters ======> adjust as needed

%% Load the g1 average across superframes and fit it

% Solver for the fits in this section (single-Gaussian and combined models):
%   'batched': fitBatchedLM.m
%   'mex':     fitVusMex.m, compiled multithreaded CPU solver, much faster, same model, bounds, window and
%              start point. Run build_vus_fit_mex once first (needs a C++ compiler and an AVX-512 CPU)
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
g1 = g1_avg; clear g1_avg;

vs = size(g1{3}); vs = vs(1:end-1); % Volume size [voxels]
num_voxels = prod(vs);

t1i = 2; % Index for tau1 --> 2 for my code, because it calculates g1 starting at tau = 0


% for j = ctp
%     g1{j} = double(g1{j});
% end

% voxelTimeseriesGUI(g1{3}, tempPDI.^0.5, 'ComplexMode', 'abs')

% Create new variables for experimental g1, with spatial dimensions stacked
g1_exp = cell(size(g1)); % Cell array of experimental g1 data with spatial dimensions vectorized/stacked
num_voxels = size(g1{3}, xDim)*size(g1{3}, zDim);
for j = ctp
    g1_exp{j} = reshape(g1{j}, num_voxels, nTau);
end

Vz0 = cell(size(ctp));
tau_V = cell(size(ctp));
Vt0 = cell(size(ctp));
tau_decayed_ind = cell(size(ctp));
voxel_quality = cell(size(ctp));
maskToUse = cell(size(ctp));
maskToUseTrueInds = cell(size(ctp));
% Struct for storing parameters of the different g1 models
ifpv = zeros(num_voxels, 1); % initial fit parameter value matrix
fpn_SG = {"v_xgp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (single Gaussian PSF model)
fit_SG = initFitParamStruct(fpn_SG, ifpv, 3);
fpn_C = {"C", "v_zgp", "F", "DC"}; % Fit parameter names (Combined parameter model)
fit_C = initFitParamStruct(fpn_C, ifpv, 3);

% ---- Loop through directional components and go through the fitting process ---- %
for j = ctp
% for j = 1:2 % Fit only negative and positive frequencies (down and up flows)
% for j = 3
    
    % Axial component of the blood flow's group velocity -- v_zgp
    [Vz0{j}, tau_V{j}] = findVzPhaseDiff(stackData(g1{j}, PP), PP); % v_zgp [m/s]
    % figure; imagesc(squeeze(unstackData(Vz0{j}, PP))); colormap(VzCmap); axis equal; axis tight; colorbar; clim([-30e-3, 30e-3])

    % Mesh method for finding v_tgp0
    % [v_zgp0, v_xgp0, p0, DC0, F0, R20] = InitvUS2DParamsWithMesh(g1adj_stacked_j, Vz0, DCR0_j, FR_j, PP, sigma, tau);
    % [Vx0, R2_Vx0] = InitVx0WithMesh2D(stackData(g1{j}, PP), Vz0, DCR0_j, FR0_j, PP, sigma, tau);
    Vt0{j} = ones(size(Vz0{j})).* 5e-3; % TESTING: uniform initial v_xgp guess
    % figure; imagesc(unstackData(Vx0, PP)); axis equal; colorbar

    % **** TO DO: create a function that looks at the confidence in the
    % angle-based Vt0, and outputs an updated Vt0 if needed, plus searches
    % for the best p0 ****
    
    % Set parameters for findTauDecayed.m
    fp.absolute_tau_ss_cutoff_s = 30e-3;
    fp.too_fast_decay_s = 5e-3;

    % Adaptively find the tau range to fit over for each pixel, and another
    % quality mask
    [tau_decayed_ind{j}, voxel_quality{j}] = findTauDecayed(g1_exp{j}, tau, t1i, fp.absolute_tau_ss_cutoff_s, fp.too_fast_decay_s);
    % figure; imagesc(unstackData(voxel_quality{j}, PP))
    % TESTING
    tau_decayed_ind{j} = ones(num_voxels, 1).*length(tau);
    voxel_quality{j} = true(num_voxels, 1);

    % Another mask
    % temp_g1_tau1_mask = squeeze(abs(g1_exp{j}(:, t1i))) > 0.4; % Note: this does not account for the static component
    temp_g1_tau1_mask_1 = squeeze(abs(real(g1_exp{j}(:, t1i)))) > 0.1; % (changed to real on 12/15/26 to account for the freq sep ringdown) Note: this does not account for the static component
    % temp_g1_tau1_mask = squeeze(real(g1_exp{j}(:, t1i))) > 0.02; % (changed to real on 12/15/26 to account for the freq sep ringdown) Note: this does not account for the static component
    temp_g1_tau1_mask_2 = squeeze(abs(g1_exp{j}(:, t1i))) > 0.2;
    temp_g1_tau1_mask = temp_g1_tau1_mask_1 & temp_g1_tau1_mask_2;
    figure; imagesc(unstackData(temp_g1_tau1_mask, PP))
    pixelTimeseriesGUI(g1{j}, unstackData(temp_g1_tau1_mask, PP), 'ComplexMode', 'abs', 'Colormap', 'gray')

    temp_g1_tau2_mask = squeeze(abs(g1_exp{j}(:, t1i + 1))) > 0.3; % Note: this does not account for the static component
    % temp_g1_tau2_mask = true(size(temp_g1_tau1_mask)); % TESTING
    % figure; imagesc(unstackData(temp_g1_tau_mask, PP))

    temp_g1_mask = squeeze(abs(g1_exp{j}(:, t1i))) > squeeze(abs(g1_exp{j}(:, t1i + 1)));
    % figure; imagesc(unstackData(temp_g1_mask, PP))

    tempMask = temp_g1_tau1_mask & temp_g1_tau2_mask & temp_g1_mask;

    % Choose the mask to use to fit certain pixels or not
    maskToUse{j} = and(voxel_quality{j}, tempMask);
    % maskToUse{j} = or(voxel_quality{j}, tempMask);
    % figure; imagesc(unstackData(maskToUse{j}, PP))
    
    maskToUseTrueInds{j} = find(maskToUse{j}).'; % indices where maskToUse is true
    
    % ---- Use batched solver ---- %
    [s, w] = gaussLegendre01(48);
    % Make vectors for bounds for fit parameters (and store in struct 'fb')
    fb.v_xgp = [0, 250e-3];
    fb.v_zgp = [-50e-3; 50e-3];
    fb.F = [0, 1];
    fb.DC = [0, 1];
    fb.k = [2, 3];
    fb.a = [0, 1];
    fb.C = [0, Inf];

    % Single-Gaussian PSF model
    tic
    fit_SG(j).lb = [fb.v_xgp(1), fb.v_zgp(1), fb.F(1), fb.DC(1), fb.k(1), fb.a(1)]; % Parameter lower bounds [v_xgp, v_zgp, F, DC, k, a]
    fit_SG(j).ub = [fb.v_xgp(2), fb.v_zgp(2), fb.F(2), fb.DC(2), fb.k(2), fb.a(2)]; % Parameter upper bounds
    
    fit_SG(j).xscale = [1e-2 1e-2 1 1 1 1];
    fit_SG(j).model = @(X, cols) vUS_2D_quad_batchModel(X, tau(cols), PP.k0, sigma, s, w);
    % vi   = find(maskToUse);  
    nv(j) = numel(maskToUseTrueInds{j});
    fit_SG(j).x0   = [Vt0{j}(maskToUseTrueInds{j}), Vz0{j}(maskToUseTrueInds{j}), ones(nv(j), 1), zeros(nv(j), 1), 2.5*ones(nv(j), 1), 0.7 .*ones(nv(j), 1)];
    fit_SG(j).opts = struct('window', tau_decayed_ind{j}(maskToUseTrueInds{j}), 't1i', 2, 'jacobian', 'analytic', 'xscale', fit_SG(j).xscale);
    if strcmp(avgFitter, 'mex')
        [fit_SG(j).x, fit_SG(j).cost, ~, fit_SG(j).conv] = fitVusMex('SG', fit_SG(j).x0, g1_exp{j}(maskToUseTrueInds{j}, :), fit_SG(j).lb, fit_SG(j).ub, fit_SG(j).opts, tau, PP.k0, [sigma(1) sigma(1) sigma(2)], s, w);
    else
        [fit_SG(j).x, fit_SG(j).cost, ~, fit_SG(j).conv] = fitBatchedLM(fit_SG(j).model, fit_SG(j).x0, g1_exp{j}(maskToUseTrueInds{j}, :), fit_SG(j).lb, fit_SG(j).ub, fit_SG(j).opts);
    end
    [fit_SG(j)] = storeFitParams(fit_SG(j), fpn_SG, fit_SG(j).x, maskToUseTrueInds{j}, PP); % Store/parse fitted parameters
    fit_SG(j).v = sqrt(fit_SG(j).v_xgp.^2 + fit_SG(j).v_zgp.^2); 
    toc

    % Combined parameter model
    fit_C(j).lb = [fb.C(1), fb.v_zgp(1), fb.F(1), fb.DC(1)];
    fit_C(j).ub = [fb.C(2), fb.v_zgp(2), fb.F(2), fb.DC(2)];
    fit_C(j).x0 = [500*ones(nv(j), 1), Vz0{j}(maskToUseTrueInds{j}), ones(nv(j), 1), zeros(nv(j), 1)];
    fit_C(j).xscale = [500, 1e-2, 1, 1];  % C in units of 500 (its typical magnitude), v_zgp x10mm/s, F, DC

    fit_C(j).model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), PP.k0);
    fit_C(j).opts = struct('window', tau_decayed_ind{j}(maskToUseTrueInds{j}), 't1i', t1i, 'jacobian', 'analytic', 'xscale', fit_C(j).xscale);
    tic
    if strcmp(avgFitter, 'mex')
        [fit_C(j).x, fit_C(j).cost, ~, fit_C(j).conv] = fitVusMex('C', fit_C(j).x0, g1_exp{j}(maskToUseTrueInds{j}, :), fit_C(j).lb, fit_C(j).ub, fit_C(j).opts, tau, PP.k0, [], [], []);
    else
        [fit_C(j).x, fit_C(j).cost, ~, fit_C(j).conv] = fitBatchedLM(fit_C(j).model, fit_C(j).x0, g1_exp{j}(maskToUseTrueInds{j}, :), fit_C(j).lb, fit_C(j).ub, fit_C(j).opts);
    end
    [fit_C(j)] = storeFitParams(fit_C(j), fpn_C, fit_C(j).x, maskToUseTrueInds{j}, PP); % Store/parse fitted parameters
    toc
   
end

fit_sfa = createStruct(fit_SG, fit_C, fpn_SG, fpn_C, maskToUse, maskToUseTrueInds, s, w, fb, nv, vs, num_voxels, t1i, tau_decayed_ind, voxel_quality);
save([PDpath, 'fit_sfa.mat'], 'fit_sfa')
clearvars fit_SG fit_C

% Plot velocities
for j = ctp
    figure; imagesc(fit_sfa.fit_SG(j).v); colormap jet; colormap; clim([0, 50e-3])
    % pixelTimeseriesGUI(g1{j}, fit_sfa.fit_SG(j).v, 'Colormap', 'jet', 'ComplexMode', 'abs')
end

% figure; imagesc(fit_sfa.fit_SG(3).v_zgp); colormap(VzCmap); clim([-30e-3, 30e-3])

testj = 2;
[temp_fitted_g1, ~] = vUS_2D_quad_batchModel(fit_sfa.fit_SG(testj).x .', tau, PP.k0, sigma, s, w); % Calculates for only the fitted pixels
test_g1 = zeros(size(maskToUse{testj}, 1), nTau);
test_g1(maskToUseTrueInds{testj}, :) = temp_fitted_g1.';
test_g1_unstacked = unstackData(test_g1, PP);
pixelTimeseriesGUI({g1{testj}, test_g1_unstacked}, fit_sfa.fit_SG(testj).v, 'Colormap', 'jet', 'ComplexMode', 'abs', 'Clim', [0, 50e-3])

%% Load and fit each individual superframe, with some parameters constrained by what the superframe average fit suggests

% Solver for the fits in this section (single-Gaussian and combined models):
%   'batched': fitBatchedLM.m
%   'mex':     fitVusMex.m, compiled multithreaded CPU solver, much faster, same model, bounds, window and
%              start point. It also returns R2 / R2_adj / AIC, so the model curves are not evaluated in MATLAB. Run build_vus_fit_mex once first (needs a C++ compiler and an AVX-512 CPU)
% perFrameFitter = 'batched';
perFrameFitter = 'mex';
if ~any(strcmp(perFrameFitter, {'batched', 'mex'}))
    error('perFrameFitter must be ''batched'' or ''mex''.')
elseif strcmp(perFrameFitter, 'mex') && exist('vus_fit_mex', 'file') ~= 3
    error('vus_fit_mex is not compiled. Run build_vus_fit_mex once, then rerun this section.')
end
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

% warning('The code is not designed to save properly for multiple j')
for fi = files_to_fit
% for fi = 2:endFile
% for fi = endFile:-1:startFile
% for fi = 1
    disp(fi)
    tic
    % Choose and load the g1 superframe average: g1_avg.mat file (from calc_g1_avg.m)
    load([PDpath, 'fUSdata-', num2str(fi), '.mat'], 'g1')
    
    for j = ctp
        g1{j} = double(g1{j});
    end
    
    % voxelTimeseriesGUI(g1{3}, tempPDI.^0.5, 'ComplexMode', 'abs')
    
    % Create new variables for experimental g1, with spatial dimensions stacked
    g1_exp = cell(size(g1)); % Cell array of experimental g1 data with spatial dimensions vectorized/stacked
    for j = ctp
    % for j = 3
        g1_exp{j} = reshape(g1{j}, num_voxels, nTau);
    end
    
    % Struct for storing parameters of the different g1 models
    ifpv = zeros(num_voxels, 1); % initial fit parameter value matrix
    fpn_SG = {"v_xgp", "v_zgp", "F", "DC", "k", "a"}; % Fit parameter names (single Gaussian PSF model)
    fit_SG = initFitParamStruct(fpn_SG, ifpv, 3);
    fpn_C = {"C", "v_zgp", "F", "DC"}; % Fit parameter names (Combined parameter model)
    fit_C = initFitParamStruct(fpn_C, ifpv, 3);
    
    % ---- Use batched solver ---- %
    if ~exist('maskToUseTrueInds', 'var')
        maskToUseTrueInds = fit_sfa.maskToUseTrueInds;
    end

    % ---- Loop through directional components and go through the fitting process ---- %
    for j = ctp
    % for j = 1:2 % Fit only negative and positive frequencies (down and up flows)
    % for j = 3
        
        % Axial component of the blood flow's group velocity -- v_zgp
        [Vz0{j}, tau_V{j}] = findVzPhaseDiff(stackData(g1{j}, PP), PP); % v_zgp [m/s]
        % figure; imagesc(squeeze(max(unstackData(Vz0, PP), [], 1))'); colormap(VzCmap); axis equal; colorbar; clim([-30e-3, 30e-3])
        % volumeViewer(abs(unstackData(Vz0, PP)))
    
        % Mesh method for finding v_tgp0
        % [v_zgp0, v_xgp0, p0, DC0, F0, R20] = InitvUS2DParamsWithMesh(g1adj_stacked_j, Vz0, DCR0_j, FR_j, PP, sigma, tau);
        % [Vx0, R2_Vx0] = InitVx0WithMesh2D(stackData(g1{j}, PP), Vz0, DCR0_j, FR0_j, PP, sigma, tau);
        Vt0{j} = ones(size(Vz0{j})).* 5e-3; % TESTING: uniform initial v_xgp guess
        % figure; imagesc(unstackData(Vx0, PP)); axis equal; colorbar

        % Single-Gaussian PSF model
        % tic
        % Parameter lower and upper bounds [v_xgp, v_zgp, F, DC, k, a]
        fit_SG(j).lb = fit_sfa.fit_SG(j).x; % Initialize most to the superframe-averaged fit results
        fit_SG(j).ub = fit_sfa.fit_SG(j).x;
        % Allow DC and v to be free
        fit_SG(j).lb(:, 4) = fit_sfa.fb.DC(1);    fit_SG(j).ub(:, 4) = fit_sfa.fb.DC(2); % Allow DC to be free
        fit_SG(j).lb(:, 1) = fit_sfa.fb.v_xgp(1); fit_SG(j).ub(:, 1) = fit_sfa.fb.v_xgp(2); % v_xgp
        fit_SG(j).lb(:, 2) = fit_sfa.fb.v_zgp(1); fit_SG(j).ub(:, 2) = fit_sfa.fb.v_zgp(2); % v_zgp

        fit_SG(j).xscale = fit_sfa.fit_SG(j).xscale;
        fit_SG(j).model = @(X, cols) vUS_2D_quad_batchModel(X, tau(cols), PP.k0, sigma, s, w);
        fit_SG(j).opts   = fit_sfa.fit_SG(j).opts;
        fit_SG(j).x0   = fit_sfa.fit_SG(j).x0; fit_SG(j).x0(:, 2) = Vz0{j}(maskToUseTrueInds{j});% Use the same initial values, except for the phase-based Vz0
        if strcmp(perFrameFitter, 'mex')
            [fit_SG(j).x, fit_SG(j).cost, ~, fit_SG(j).conv, st] = fitVusMex('SG', fit_SG(j).x0, g1_exp{j}(maskToUseTrueInds{j}, :), fit_SG(j).lb, fit_SG(j).ub, fit_SG(j).opts, tau, PP.k0, [sigma(1) sigma(1) sigma(2)], s, w);
            fit_SG(j).R2 = st.R2; fit_SG(j).R2_adj = st.R2_adj; fit_SG(j).AIC = st.AIC;
        else
            [fit_SG(j).x, fit_SG(j).cost, ~, fit_SG(j).conv] = fitBatchedLM(fit_SG(j).model, fit_SG(j).x0, g1_exp{j}(maskToUseTrueInds{j}, :), fit_SG(j).lb, fit_SG(j).ub, fit_SG(j).opts);
        end
        [fit_SG(j)] = storeFitParams(fit_SG(j), fpn_SG, fit_SG(j).x, maskToUseTrueInds{j}, PP); % Store/parse fitted parameters
        fit_SG(j).v = sqrt(fit_SG(j).v_xgp.^2 + fit_SG(j).v_zgp.^2);
        % toc

        % Combined parameter model
        % Parameter lower and upper bounds [C, v_zgp, F, DC]
        fit_C(j).lb = fit_sfa.fit_C(j).x;
        fit_C(j).ub = fit_sfa.fit_C(j).x;
        fit_C(j).lb(:, 4) = fit_sfa.fb.DC(1); fit_C(j).ub(:, 4) = fit_sfa.fb.DC(2); % Allow DC to be free
        fit_C(j).lb(:, 1) = fit_sfa.fb.C(1); fit_C(j).ub(:, 1) = fit_sfa.fb.C(2); % C
        fit_C(j).lb(:, 2) = fit_sfa.fb.v_zgp(1); fit_C(j).ub(:, 2) = fit_sfa.fb.v_zgp(2); % v_zgp

        fit_C(j).x0 = fit_sfa.fit_C(j).x0; fit_C(j).x0(:, 2) = Vz0{j}(maskToUseTrueInds{j});
        fit_C(j).xscale = fit_sfa.fit_C(j).xscale;  % C in units of 500 (its typical magnitude), v_zgp x10mm/s, F, DC
    
        fit_C(j).model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), PP.k0);
        fit_C(j).opts = fit_sfa.fit_C(j).opts;
        % tic
        if strcmp(perFrameFitter, 'mex')
            [fit_C(j).x, fit_C(j).cost, ~, fit_C(j).conv, st] = fitVusMex('C', fit_C(j).x0, g1_exp{j}(maskToUseTrueInds{j}, :), fit_C(j).lb, fit_C(j).ub, fit_C(j).opts, tau, PP.k0, [], [], []);
            fit_C(j).R2 = st.R2; fit_C(j).R2_adj = st.R2_adj; fit_C(j).AIC = st.AIC;
        else
            [fit_C(j).x, fit_C(j).cost, ~, fit_C(j).conv] = fitBatchedLM(fit_C(j).model, fit_C(j).x0, g1_exp{j}(maskToUseTrueInds{j}, :), fit_C(j).lb, fit_C(j).ub, fit_C(j).opts);
        end
        [fit_C(j)] = storeFitParams(fit_C(j), fpn_C, fit_C(j).x, maskToUseTrueInds{j}, PP); % Store/parse fitted parameters
        % toc
       
        % Calculate the fitted g1 curves for each valid pixel
        % g1_model_SG_stacked = zeros(num_voxels, nTau);
        % g1_model_C_stacked = zeros(num_voxels, nTau);
        % 
        % parfor vi = 1:num_voxels % voxel index
        %     if maskToUse(vi) % If the voxel was fitted
        %         x_SG = [fit_SG(j).v_tgp_stacked(vi), fit_SG(j).v_zgp_stacked(vi), fit_SG(j).F_stacked(vi), fit_SG(j).DC_stacked(vi), fit_SG(j).k_stacked(vi), fit_SG(j).a_stacked(vi)];
        %         x_C = [fit_C(j).C_stacked(vi), fit_C(j).v_zgp_stacked(vi), fit_C(j).F_stacked(vi), fit_C(j).DC_stacked(vi)];
        % 
        %         % g1_model(vi, :) = vUS_3D_num_wrapper(x, tau, PP.k0, sigma);
        %         g1_model_SG_stacked(vi, :) = vUS_3D_quad_vec(x_SG, tau, PP.k0, sigma_SG, s, w);
        %         g1_model_C_stacked(vi, :) = vUS_3D_combined_complex_Jac(x_C, tau, PP.k0);
        % 
        %     end
        % end
        if strcmp(perFrameFitter, 'batched')   % 'mex' already filled R2, R2_adj and AIC above
            [g1_model_SG_stacked, ~] = vUS_2D_quad_batchModel(fit_SG(j).x.', tau, PP.k0, sigma, s, w); % Calculates for only the fitted pixels
            [g1_model_C_stacked, ~] = vUS_3D_combined_batchModel(fit_C(j).x.', tau, PP.k0); % Calculates for only the fitted pixels
    
            % Calculate fitting quality metrics
            tau_mask = (fit_sfa.t1i:nTau);
            fit_SG(j).R2 = calcR2(g1_model_SG_stacked(tau_mask, :).', g1_exp{j}(maskToUseTrueInds{j}, tau_mask), 2);
            fit_C(j).R2 = calcR2(g1_model_C_stacked(tau_mask, :).', g1_exp{j}(maskToUseTrueInds{j}, tau_mask), 2);
        
            fit_SG(j).R2_adj = calcR2_adj(g1_model_SG_stacked(tau_mask, :).', g1_exp{j}(maskToUseTrueInds{j}, tau_mask), 2, numel(fpn_SG));
            fit_C(j).R2_adj = calcR2_adj(g1_model_C_stacked(tau_mask, :).', g1_exp{j}(maskToUseTrueInds{j}, tau_mask), 2, numel(fpn_C));
        
            fit_SG(j).AIC = calcAIC(g1_model_SG_stacked(tau_mask, :).', g1_exp{j}(maskToUseTrueInds{j}, tau_mask), 2, numel(fpn_SG));
            fit_C(j).AIC = calcAIC(g1_model_C_stacked(tau_mask, :).', g1_exp{j}(maskToUseTrueInds{j}, tau_mask), 2, numel(fpn_C));
        end
    end

    % Save fit results
    save([PDpath, 'fit_results-', num2str(fi)], 'fit_SG', 'fit_C', 'Vz0', 'Vt0', 'perFrameFitter')
    % voxelTimeseriesGUI({g1{3}, unstackData(g1_model_RCA_stacked, PP)}, fit_RCA.v, 'ComplexMode', 'abs', 'Colormap', 'jet')
    clearvars fit_SG fit_C g1 g1_exp
    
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