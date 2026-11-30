%% Description

% Reconstruct the raw RF data of a row-column array (RC15gV) acquisition folder with the GPU rcabeam library
% (RCA_DAS_rcabeam), one IQ file per RF file. Counterpart of RCA_ffdas_recon.m and of the Verasonics recon loops
% (RCA_VerasonicsRecon_loop.m, RCA_VerasonicsRecon_loop_unstackedFrames.m), without needing the Verasonics software.

% Input folder: params.mat (structure P) and either
%           RF-<maxAngle>-<na>-<frameRate>-<numFrames>-1-<file #>.mat   (RcvData)         Verasonics .mat saves, or
%           <P.fsFileName><file #, 5 digits>.rf                          (binary, int16)   Verasonics FastSave
%           RFc-<file #>.mat                                             (RcvData)         compressed by RCA_compressRF_loop.m
%         (see Opts.fileFormat)
% Output: one file per RF file in the save folder, named like the Verasonics recon output (the 'RF-' prefix is replaced; the
%         .rf and RFc files get IQ-<maxAngle>-<na>-<frameRate>-<numFrames>-1-<file #>.mat, as in the Verasonics loop for them):
%           'OPW'    IQ-...       IQ [y, x, z, frame], all 2*na acquisitions summed coherently (one pass on the GPU)
%           'RCCR'   IQ-RCCR-...  IQ_CR and IQ_RC [y, x, z, frame], each compounded over the angles
%         and PData.mat and rcabeam_recon_params.mat (the pixel grid in m, and the options used) in the save folder

% Notes:
%           - Setup is the same as RCA_DAS_rcabeam: MATLAB R2026b+ with the Parallel Computing Toolbox, and the python.exe
%             of an environment with cupy and rcabeam in Opts.pythonExe or the RCABEAM_PYTHON environment variable. Run
%             test_rcabeam_layout.m and test_RCA_DAS_rcabeam_psf.m once before trusting a recon
%           - Binary .rf files (FastSave) are read with loadBinaryRF, which gives the stacked [rowsPerFrame, colsPerFrame]
%             array, then unstackFrames, as in RCA_VerasonicsRecon_loop_unstackedFrames_fastsave.m. They are always stacked, so
%             Opts.unstackedFrames should stay true for them (false uses the array as is). The file numbers are the numbers in
%             the names (FastSave starts at 0). The channels are remapped with P.Trans.Connector inside RCA_DAS_rcabeam, as for
%             the .mat files
%           - Opts.unstackedFrames chooses how the .mat RF files are read (like the two Verasonics loops):
%               true (default)  each file holds the frames stacked in one buffer frame (RcvData is 2-D, or has a few
%                               stacked chunks), and is split with unstackFrames, as in RCA_VerasonicsRecon_loop_unstackedFrames.m
%               false           each file holds RcvData as [samples per frame, channels, frames] already, as in
%                               RCA_VerasonicsRecon_loop.m. Used as is
%           - rcabeam has no per-angle output, so there is no 'AllAngles' output (use RCA_ffdas_recon.m for that), and
%             no Trans.ElementSens weighting. See RCA_DAS_rcabeam for the other differences to RCA_DAS
%           - The pixel grid is the Verasonics recon's PData (pixel 1 at PData.Origin = [-halfProbeDist, +halfProbeDist,
%             startDepth], x increasing and y decreasing with the index), saved as PData.mat like the Verasonics loops, so
%             the volumes line up voxel by voxel with the Verasonics recon (use pixelSpacingWl = [Trans.spacing,
%             Trans.spacing, 0.5], 0.9714 wavelengths for the RC15gV, for the PData of the fUS runs). The y direction
%             follows from the PData definition, and is only checked by the simulated PSF at x = y = 0. Opts.das.grid =
%             'centered' gives RCA_DAS's centered grid (y increasing) instead, and then no PData.mat is written
%           - The IQ is complex single, demodulated to absolute time (see RCA_DAS_rcabeam), so its phase reference is not the
%             Verasonics one. Its magnitude is not scaled like the Verasonics IQ
%           - The GPU workspace is kept between files (same geometry), and released at the end

% Inputs (all optional, prompts for the folders if they are empty):
%   datapath   folder with params.mat and the RF files
%   savepath   folder to save to (default: 'IQ Data - rcabeam' inside datapath)
%   Opts fields:
%     gui              a dialog asks for the file numbers, voxel spacing, output type and whether the frames are stacked.
%                      It is shown when Opts is not given at all. With an Opts it is shown only if gui is true, and then the
%                      values in Opts are its defaults. Cancelling returns without reconstructing
%     fileRange        [first, last] RF file numbers to reconstruct (default [-Inf, Inf]: all files, including file 0)
%     fileNumbers      list of RF file numbers to reconstruct, e.g. [1:10, 15] (default [], which uses fileRange)
%     pixelSpacingWl   [x, y, z] pixel spacing in wavelengths (default [0.5, 0.5, 0.5])
%     output           'OPW' (default) or 'RCCR'
%     unstackedFrames  true (default) or false, see the Notes
%     fileFormat       'auto' (default), 'mat', 'rf' or 'rfc'. auto: the RFc-*.mat compressed files if the folder has any, else
%                      the .mat files if it has RF-*.mat files, else the .rf files named by P.fsFileName. The RFc files
%                      (RcvData (# samples per acquisition, 2*na, numElements, # frames), see compressRCA_RF) are used as is,
%                      without unstackFrames
%     overwrite        false: skip files that already have an output (default)
%     das              struct of options passed to RCA_DAS_rcabeam (frameChunk, fNumber, pythonExe, backend, ...)
%
% Output: cell array with the paths of the saved files

function IQfiles = RCA_rcabeam_recon(datapath, savepath, Opts)

    if nargin < 1 || isempty(datapath)
        datapath = uigetdir(pwd, 'Select the raw data path');
        if isequal(datapath, 0)
            error('No raw data path selected.')
        end
    end
    if nargin < 2 || isempty(savepath)
        savepath = fullfile(datapath, 'IQ Data - rcabeam');
    end
    if nargin < 3
        Opts = struct();
        showGUI = true; % called without options: ask for them
    else
        showGUI = isfield(Opts, 'gui') && Opts.gui;
    end
    Opts = setDefault(Opts, 'fileRange', [-Inf, Inf]); % all files. File numbers can start at 0 (FastSave .rf files)
    Opts = setDefault(Opts, 'fileNumbers', []);
    Opts = setDefault(Opts, 'pixelSpacingWl', [0.5, 0.5, 0.5]);
    Opts = setDefault(Opts, 'output', 'OPW');
    Opts = setDefault(Opts, 'unstackedFrames', true);
    Opts = setDefault(Opts, 'fileFormat', 'auto');
    Opts = setDefault(Opts, 'overwrite', false);
    Opts = setDefault(Opts, 'das', struct());

    %% Load the acquisition parameters
    S = load(fullfile(datapath, 'params.mat'), 'P');
    P = S.P;
    if ~isfield(P, 'numFramesPerBuffer') && isfield(P, 'numFramesPerBuff') % older P structures
        P.numFramesPerBuffer = P.numFramesPerBuff;
    end
    if ~isequal(P.Trans.name, 'RC15gV')
        error('This is for the RC15gV row-column array, not %s', P.Trans.name)
    end

    c = P.Resource.Parameters.speedOfSound;
    wl = c / (P.Trans.frequency * 1e6);

    %% Find the RF files, in order of file number
    [f, fileNum, fmt] = findRFFiles(datapath, P, Opts.fileFormat);
    fprintf('%d RF files (.%s) in %s\n', numel(f), fmt, datapath)

    %% Options from the dialog
    if showGUI
        Opts = reconDialog(Opts, fileNum, P, wl, datapath, savepath, fmt);
        if isempty(Opts)
            fprintf('Reconstruction cancelled.\n')
            IQfiles = {};
            return
        end
    end

    %% Choose the files
    if ~isempty(Opts.fileNumbers)
        missing = setdiff(Opts.fileNumbers, fileNum);
        if ~isempty(missing)
            warning('No RF file for file number(s) %s, skipping them', mat2str(missing(:)'))
        end
        sel = ismember(fileNum, Opts.fileNumbers);
        what = sprintf('the file numbers %s', mat2str(Opts.fileNumbers(:)'));
    else
        sel = fileNum >= Opts.fileRange(1) & fileNum <= Opts.fileRange(2);
        what = sprintf('the file range [%g, %g]', Opts.fileRange(1), Opts.fileRange(2));
    end
    f = f(sel);
    fileNum = fileNum(sel);
    if isempty(f)
        error('No RF files in %s in %s', datapath, what)
    end

    outputMode = lower(Opts.output);
    switch outputMode
        case 'opw'
            namePrefix = 'IQ-';
            Opts.das.sumOnly = true;
        case 'rccr'
            namePrefix = 'IQ-RCCR-';
            Opts.das.sumOnly = false;
        case 'allangles'
            error('rcabeam has no per-angle output. Use RCA_ffdas_recon with Opts.output = ''AllAngles''.')
        otherwise
            error('Unknown output type "%s". Use OPW or RCCR.', Opts.output)
    end

    useGPU = ~isfield(Opts.das, 'backend') || strcmpi(Opts.das.backend, 'rcabeam');
    if useGPU && gpuDeviceCount == 0
        error('No supported GPU found. The rcabeam backend needs an NVIDIA GPU.')
    end

    pix = Opts.pixelSpacingWl * wl; % [x, y, z] in m

    if ~exist(savepath, 'dir')
        mkdir(savepath)
    end

    %% Reconstruct
    cleanup = onCleanup(@() RCA_DAS_rcabeam('clear')); % release the GPU workspace, also after an error or Ctrl+C
    IQfiles = {};
    for k = 1:numel(f)
        if any(strcmp(fmt, {'rf', 'rfc'}))
            % like the Verasonics loops: IQ-<maxAngle>-<na>-<frameRate>-<numFramesPerBuffer>-1-<file #>
            outName = sprintf('%s%d-%d-%d-%d-1-%d.mat', namePrefix, round(P.maxAngle), P.na, round(P.frameRate), P.numFramesPerBuffer, fileNum(k));
        else
            outName = [namePrefix, f(k).name(4:end)]; % replace the 'RF-' prefix
        end
        outFile = fullfile(savepath, outName);
        if exist(outFile, 'file') && ~Opts.overwrite
            fprintf('%s already exists, skipping.\n', outName)
            IQfiles{end+1} = outFile; %#ok<AGROW>
            continue
        end

        tic
        if strcmp(fmt, 'rf')
            RcvData = loadBinaryRF(fullfile(f(k).folder, f(k).name), P); % stacked [rowsPerFrame, colsPerFrame], int16
        else
            S = load(fullfile(f(k).folder, f(k).name), 'RcvData');
            RcvData = S.RcvData;
            clear S
        end
        if strcmp(fmt, 'rfc')
            r = RcvData; % (# samples per acquisition, 2*na, numElements, # frames), already unstacked and remapped
            frameDim = 4;
        elseif Opts.unstackedFrames
            r = unstackFrames(RcvData, P); % (# samples per frame, # channels, # frames)
            frameDim = 3;
        else
            r = RcvData;
            if iscell(r), r = r{1}; end
            frameDim = 3;
        end
        clear RcvData

        % RCA_DAS_rcabeam takes the frame count from P.numSubFrames when that exists, so make sure it matches this file
        Pk = P;
        if isfield(Pk, 'numSubFrames')
            Pk.numSubFrames = size(r, frameDim);
        end

        [IQ_CR, IQ_RC, grid] = RCA_DAS_rcabeam(r, Pk, pix(2), pix(1), pix(3), Opts.das);
        clear r

        % Verasonics IQ files are [y, x, z, frame]; RCA_DAS_rcabeam is [x, y, z, frame]
        switch outputMode
            case 'opw' % with sumOnly, IQ_CR holds the coherent sum of both
                IQ = permute(IQ_CR, [2, 1, 3, 4]);
                save(outFile, 'IQ', '-v7.3', '-nocompression')
            case 'rccr'
                IQ_CR = permute(IQ_CR, [2, 1, 3, 4]);
                IQ_RC = permute(IQ_RC, [2, 1, 3, 4]);
                save(outFile, 'IQ_CR', 'IQ_RC', '-v7.3', '-nocompression')
        end
        clear IQ IQ_CR IQ_RC

        IQfiles{end+1} = outFile; %#ok<AGROW>
        fprintf('RF file %d reconstructed and saved as %s (%.1f s)\n', fileNum(k), outName, toc)
    end

    if exist('grid', 'var') % not set if every file was skipped
        % PData like the Verasonics recon's: size is [# rows (y), # columns (x), # sections (z)], PDelta and Origin in wavelengths
        if ~isfield(Opts.das, 'grid') || strcmpi(Opts.das.grid, 'verasonics')
            PData.Coord = 'rectangular';
            PData.PDelta = Opts.pixelSpacingWl;
            PData.Size = [numel(grid.y), numel(grid.x), numel(grid.z)];
            PData.Origin = [grid.x(1), grid.y(1), grid.z(1)] / wl;
            save(fullfile(savepath, 'PData.mat'), 'PData')
        end

        ReconOpts = Opts; %#ok<NASGU>
        save(fullfile(savepath, 'rcabeam_recon_params.mat'), 'grid', 'ReconOpts') % grid (m) is the same for every file
    end

end


%% The RF files of the folder, sorted by file number: struct array f (name, folder), the file numbers, and the format ('mat' or 'rf')
function [f, fileNum, fmt] = findRFFiles(datapath, P, fileFormat)

    fileFormat = lower(fileFormat);
    if ~ismember(fileFormat, {'auto', 'mat', 'rf', 'rfc'})
        error('Opts.fileFormat must be auto, mat, rf or rfc')
    end

    % compressed .mat saves (RCA_compressRF_loop.m): RFc-<file #>.mat
    fc = dir(fullfile(datapath, 'RFc-*.mat'));
    tokc = regexp({fc.name}, '^RFc-(\d+)\.mat$', 'tokens', 'once');
    isC = ~cellfun(@isempty, tokc);
    fc = fc(isC);
    numC = cellfun(@(t) str2double(t{1}), tokc(isC));

    % .mat saves: RF-...-<file #>.mat
    fm = dir(fullfile(datapath, 'RF-*.mat'));
    tokm = regexp({fm.name}, '^RF-.*-(\d+)\.mat$', 'tokens', 'once');
    isM = ~cellfun(@isempty, tokm);
    fm = fm(isM);
    numM = cellfun(@(t) str2double(t{1}), tokm(isM));

    % binary FastSave files: <P.fsFileName><5 digit file #>.rf
    fr = struct('name', {}, 'folder', {});
    numR = [];
    if isfield(P, 'fsFileName') && ~isempty(P.fsFileName)
        fr = dir(fullfile(datapath, '*.rf'));
        tokr = regexp({fr.name}, ['^', regexptranslate('escape', P.fsFileName), '(\d+)\.rf$'], 'tokens', 'once');
        isR = ~cellfun(@isempty, tokr);
        fr = fr(isR);
        numR = cellfun(@(t) str2double(t{1}), tokr(isR));
    end

    switch fileFormat
        case 'auto'
            if ~isempty(fc)
                fmt = 'rfc';
                if ~isempty(fm) || ~isempty(fr)
                    fprintf('The folder also has uncompressed RF files, using the RFc-*.mat files (Opts.fileFormat to choose)\n')
                end
            elseif ~isempty(fm)
                fmt = 'mat';
                if ~isempty(fr)
                    fprintf('The folder has both .mat and .rf RF files, using the .mat files (Opts.fileFormat = ''rf'' for the others)\n')
                end
            elseif ~isempty(fr)
                fmt = 'rf';
            else
                error('No RF files in %s (RFc-<file #>.mat, RF-*-<file #>.mat, or <P.fsFileName><file #>.rf)', datapath)
            end
        case 'rfc'
            fmt = 'rfc';
        case 'mat'
            fmt = 'mat';
        case 'rf'
            fmt = 'rf';
            if ~isfield(P, 'fsFileName')
                error('P has no fsFileName, so the .rf file names are unknown')
            end
    end
    switch fmt
        case 'mat', f = fm; fileNum = numM;
        case 'rfc', f = fc; fileNum = numC;
        otherwise,  f = fr; fileNum = numR;
    end
    if isempty(f)
        error('No %s RF files in %s', fmt, datapath)
    end
    [fileNum, order] = sort(fileNum);
    f = f(order);

end


%% Options dialog (modal). Shows the options of Opts as the defaults. Returns the updated Opts, or [] if cancelled
function Opts = reconDialog(Opts, fileNum, P, wl, datapath, savepath, fmt)

    result = [];

    % Geometry for the voxel count (same formulas as RCA_DAS_rcabeam's Verasonics grid)
    L = P.Trans.spacingMm / 1e3 * P.numElements / wl; % probe width in wavelengths
    depthWl = P.endDepth - P.startDepth;
    if isfield(P.Trans, 'spacing')
        sp = P.Trans.spacing;
    else
        sp = P.Trans.spacingMm / 1e3 / wl;
    end
    presetNames = {'Half wavelength (0.5, 0.5, 0.5)', sprintf('Verasonics fUS PData (%.4g, %.4g, 0.5)', sp, sp), 'Custom'};
    presetVals = {[0.5, 0.5, 0.5], [sp, sp, 0.5]};
    pd0 = reshape(Opts.pixelSpacingWl, 1, 3);
    preset0 = 3;
    for i = 1:2
        if max(abs(pd0 - presetVals{i})) < 1e-6, preset0 = i; end
    end
    out0 = upper(Opts.output);
    if ~ismember(out0, {'OPW', 'RCCR'}), out0 = 'OPW'; end

    fig = uifigure('Name', 'rcabeam reconstruction', 'Position', [100, 100, 620, 400], ...
        'WindowStyle', 'modal', 'CloseRequestFcn', @(src, ~) uiresume(src));
    movegui(fig, 'center')
    g = uigridlayout(fig, [11, 2]);
    g.ColumnWidth = {190, '1x'};
    g.RowHeight = {24, 24, 24, 28, 28, 28, 24, 28, 28, '1x', 32};
    g.Padding = [16, 16, 16, 16];

    addLabel(g, 1, 'Raw data folder'); lbl(g, 1, datapath);
    addLabel(g, 2, 'Save folder'); lbl(g, 2, savepath);
    gaps = '';
    if numel(fileNum) < max(fileNum) - min(fileNum) + 1, gaps = ' (with gaps)'; end
    addLabel(g, 3, 'RF files found'); lbl(g, 3, sprintf('%d .%s files, file numbers %d to %d%s', numel(fileNum), fmt, min(fileNum), max(fileNum), gaps));

    addLabel(g, 4, 'File numbers to reconstruct');
    eFiles = uieditfield(g, 'text', 'Value', fileNumbersText(Opts, fileNum), ...
        'Tooltip', 'e.g. 1:20, or 3, 7, 10:12, or 1:2:9 (first:step:last), or "all"');
    eFiles.Layout.Row = 4; eFiles.Layout.Column = 2;

    addLabel(g, 5, 'Voxel spacing preset');
    ddPreset = uidropdown(g, 'Items', presetNames, 'ItemsData', 1:3, 'Value', preset0, 'ValueChangedFcn', @onPreset);
    ddPreset.Layout.Row = 5; ddPreset.Layout.Column = 2;

    addLabel(g, 6, 'Spacing x, y, z (wavelengths)');
    gs = uigridlayout(g, [1, 3]); gs.Layout.Row = 6; gs.Layout.Column = 2;
    gs.Padding = [0, 0, 0, 0]; gs.ColumnSpacing = 8;
    eSp = gobjects(1, 3);
    for i = 1:3
        eSp(i) = uieditfield(gs, 'numeric', 'Value', pd0(i), 'Limits', [0.01, Inf], 'ValueChangedFcn', @onSpacing);
    end

    addLabel(g, 7, 'Volume'); lVol = lbl(g, 7, '');

    addLabel(g, 8, 'Output');
    ddOut = uidropdown(g, 'Items', {'OPW sum (single IQ volume)', 'Separate C-R and R-C volumes (RCCR, for XDoppler)'}, ...
        'ItemsData', {'OPW', 'RCCR'}, 'Value', out0);
    ddOut.Layout.Row = 8; ddOut.Layout.Column = 2;

    addLabel(g, 9, 'Frames in the RF files');
    cbStack = uicheckbox(g, 'Text', 'Stacked in one buffer frame (apply unstackFrames)', 'Value', logical(Opts.unstackedFrames), ...
        'Tooltip', 'On: like RCA_VerasonicsRecon_loop_unstackedFrames (always for binary .rf files). Off: RcvData is already [samples, channels, frames]');
    cbStack.Layout.Row = 9; cbStack.Layout.Column = 2;

    gb = uigridlayout(g, [1, 3]); gb.Layout.Row = 11; gb.Layout.Column = [1, 2];
    gb.Padding = [0, 0, 0, 0]; gb.ColumnWidth = {'1x', 100, 120};
    bCancel = uibutton(gb, 'Text', 'Cancel', 'ButtonPushedFcn', @(~, ~) uiresume(fig), 'Tag', 'cancel');
    bCancel.Layout.Column = 2;
    bOK = uibutton(gb, 'Text', 'Reconstruct', 'ButtonPushedFcn', @onOK, 'Tag', 'ok', 'FontWeight', 'bold');
    bOK.Layout.Column = 3;

    updateVolume()
    uiwait(fig)
    if isvalid(fig), delete(fig), end
    Opts = result;


    function onPreset(~, ~)
        if ddPreset.Value <= 2
            for k = 1:3, eSp(k).Value = presetVals{ddPreset.Value}(k); end
        end
        updateVolume()
    end

    function onSpacing(~, ~)
        ddPreset.Value = 3;
        for k = 1:2
            if max(abs([eSp.Value] - presetVals{k})) < 1e-6, ddPreset.Value = k; end
        end
        updateVolume()
    end

    function updateVolume()
        v = [eSp.Value];
        n = [ceil(round(L / v(1), 9)), ceil(round(L / v(2), 9)), ceil(round(depthWl / v(3), 9))]; % x, y, z
        lVol.Text = sprintf('%d x %d x %d voxels (x, y, z), %.1f MB per volume (complex single)', n, prod(n) * 8 / 1e6);
    end

    function onOK(~, ~)
        try
            nums = parseFileNumbers(eFiles.Value, fileNum);
        catch err
            uialert(fig, err.message, 'File numbers')
            return
        end
        if isempty(intersect(nums, fileNum))
            uialert(fig, sprintf('None of these file numbers has an RF file (found %d to %d).', min(fileNum), max(fileNum)), 'File numbers')
            return
        end
        result = Opts;
        result.fileNumbers = nums;
        result.pixelSpacingWl = [eSp.Value];
        result.output = ddOut.Value;
        result.unstackedFrames = cbStack.Value;
        uiresume(fig)
    end

end


function addLabel(g, row, txt)

    l = uilabel(g, 'Text', txt, 'HorizontalAlignment', 'right');
    l.Layout.Row = row; l.Layout.Column = 1;

end


function l = lbl(g, row, txt)

    l = uilabel(g, 'Text', txt, 'Tooltip', txt);
    l.Layout.Row = row; l.Layout.Column = 2;

end


%% The file numbers shown at first: the ones set in Opts, or the files inside Opts.fileRange
function s = fileNumbersText(Opts, fileNum)

    if ~isempty(Opts.fileNumbers)
        n = Opts.fileNumbers(:)';
    else
        n = fileNum(fileNum >= Opts.fileRange(1) & fileNum <= Opts.fileRange(2));
        n = n(:)';
    end
    if isempty(n)
        n = fileNum(:)';
    end
    if numel(n) > 1 && all(diff(n) == 1)
        s = sprintf('%d:%d', n(1), n(end));
    else
        s = char(strjoin(string(n), ', '));
    end

end


%% File numbers from text like '1:20', '3, 7, 10:12' or '1:2:9' (first:step:last), or 'all'. Errors on anything else
function n = parseFileNumbers(txt, available)

    txt = lower(strtrim(txt));
    if isempty(txt) || strcmp(txt, 'all')
        n = available(:)';
        return
    end
    n = [];
    parts = strsplit(txt, {',', ';', ' '}, 'CollapseDelimiters', true);
    for i = 1:numel(parts)
        t = parts{i};
        if isempty(t), continue, end
        % (a regexp with optional groups and 'tokens' only returns the first number here, so split at the colons instead)
        if isempty(regexp(t, '^\d+(:\d+){0,2}$', 'once'))
            error('Can''t read "%s". Use file numbers like 1:20 or 3, 7, 10:12.', t)
        end
        v = str2double(strsplit(t, ':'));
        switch numel(v)
            case 1
                n = [n, v]; %#ok<AGROW>
            case 2
                n = [n, v(1) : v(2)]; %#ok<AGROW>
            case 3
                n = [n, v(1) : v(2) : v(3)]; %#ok<AGROW>
        end
    end
    n = unique(n);

end


function S = setDefault(S, name, val)
    if ~isfield(S, name)
        S.(name) = val;
    end
end
