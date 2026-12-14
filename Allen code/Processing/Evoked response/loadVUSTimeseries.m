function [VT_SG, VT_RCA, CT_C] = loadVUSTimeseries(FRpath, chunkNums, cacheFile)
%% Description:
%   Load the fitted speed (SG and RCA models) and C (combined model) of every chunk into time series.
%   The files are read in parallel (parfor) the first time, and the result is kept in a small cache file,
%   so later calls take seconds. The cache is rebuilt by itself if the chunk list or any fit result file
%   has changed since it was written.
%
% Inputs:
%   FRpath: folder with the fit_results_chunk-N.mat files (from main_vUS_3D_LE.m)
%   chunkNums: chunk file numbers to load, in time order
%   cacheFile: (optional) default <FRpath>\vUS_timeseries_cache.mat; '' to neither read nor write a cache
%
% Outputs:
%   VT_SG, VT_RCA, CT_C: single, (x, y, z, chunk). Voxels that were not fitted are 0

    if nargin < 3, cacheFile = fullfile(FRpath, 'vUS_timeseries_cache.mat'); end
    chunkNums = chunkNums(:).';
    nc = numel(chunkNums);
    names = "fit_results_chunk-" + chunkNums + ".mat";

    % Size and date of each source file, to tell whether a cache is still valid
    d = dir(fullfile(FRpath, 'fit_results_chunk-*.mat'));
    [found, loc] = ismember(names, string({d.name}));
    if ~all(found)
        error('loadVUSTimeseries:missing', '%d fit result file(s) are missing in %s, e.g. %s', nnz(~found), FRpath, names(find(~found, 1)))
    end
    source = [chunkNums.', [d(loc).bytes].', [d(loc).datenum].'];

    t0 = tic;
    if ~isempty(cacheFile) && isfile(cacheFile)
        try
            C = load(cacheFile, 'source');
            if isequal(C.source, source)
                C = load(cacheFile, 'mask', 'v_SG', 'v_RCA', 'c_C');
                VT_SG  = unpack(C.v_SG,  C.mask);
                VT_RCA = unpack(C.v_RCA, C.mask);
                CT_C   = unpack(C.c_C,   C.mask);
                fprintf('Loaded %d chunks from the cache in %.1f s\n', nc, toc(t0))
                return
            end
        catch err % e.g. a damaged file: read the fit results again
            warning('loadVUSTimeseries:cache', 'Could not read the cache file: %s', err.message)
        end
    end

    fprintf('Reading %d fit result files (only needed once)...\n', nc)
    files = fullfile(FRpath, names);
    [sg1, rca1, c1] = readChunk(files(1));
    VT_SG = zeros([size(sg1, 1:3), nc], 'single'); % preallocate: growing with cat copies everything at every step
    VT_RCA = VT_SG;
    CT_C = VT_SG;
    VT_SG(:, :, :, 1) = sg1; VT_RCA(:, :, :, 1) = rca1; CT_C(:, :, :, 1) = c1;
    nWorkers = Inf; % read in parallel
    try
        gcp; % starts the pool, if there is none
    catch err % no Parallel Computing Toolbox, or the pool won't start: read one file at a time
        warning('loadVUSTimeseries:pool', 'No parallel pool, so this will be slow: %s', err.message)
        nWorkers = 0;
    end
    parfor (k = 2:nc, nWorkers)
        [sg, rca, c] = readChunk(files(k));
        VT_SG(:, :, :, k) = sg;
        VT_RCA(:, :, :, k) = rca;
        CT_C(:, :, :, k) = c;
    end
    fprintf('Read %d files in %.1f min\n', nc, toc(t0)/60)

    if ~isempty(cacheFile)
        mask = any(VT_SG ~= 0 | VT_RCA ~= 0 | CT_C ~= 0, 4); % keep only the fitted voxels
        v_SG = pack(VT_SG, mask);
        v_RCA = pack(VT_RCA, mask);
        c_C = pack(CT_C, mask);
        partFile = [char(cacheFile) '.partial']; % renamed when complete, so a failed save leaves no broken cache
        try
            save(partFile, 'source', 'mask', 'v_SG', 'v_RCA', 'c_C', '-v7.3', '-nocompression')
            [ok, msg] = movefile(partFile, cacheFile, 'f');
            if ~ok, error('loadVUSTimeseries:rename', '%s', msg), end
        catch err
            if isfile(partFile), delete(partFile), end
            warning('loadVUSTimeseries:cache', 'Could not write the cache file: %s', err.message)
        end
    end
end

function [sg, rca, c] = readChunk(file)
    S = load(file, 'fit_SG', 'fit_RCA', 'fit_C');
    sg = single(S.fit_SG.v);
    rca = single(S.fit_RCA.v);
    c = single(S.fit_C.C);
end

function P = pack(V, mask) % (x, y, z, chunk) --> (fitted voxel, chunk)
    V = reshape(V, numel(mask), []);
    P = V(mask(:), :);
end

function V = unpack(P, mask) % (fitted voxel, chunk) --> (x, y, z, chunk)
    V = zeros(numel(mask), size(P, 2), 'single');
    V(mask(:), :) = P;
    V = reshape(V, [size(mask, 1:3), size(P, 2)]);
end
