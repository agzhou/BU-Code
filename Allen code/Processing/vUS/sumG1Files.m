function g1_sum = sumG1Files(files, sliceDim, nWorkers)
%% Description:
%   Sum g1 over many data files, and over the slice dimension within each file, optionally loading the files in
%   parallel. Used by calc_g1_avg_fast.m and calc_g1_avg_LE_fast.m. Each worker loads and sums its own share of the
%   files, so only one partial sum per worker (not the 3+ GB g1 arrays) is sent back.
%
%   Parallel loading only helps when the files are on a fast drive or already in memory: decoding a 20-slice block
%   takes about 13 s of CPU. On the USB hard drive in the 12/1 tests, a block took 26 s alone, and 34-43 s with 2-4
%   workers (parallel reads make the drive seek, and starting the pool took about 30 s). With the files in
%   memory, 4 workers took 8.4 s per block instead of 13 s. Each worker needs room for a whole file in memory.
%
% Inputs:
%   files: cell array (or string array) of full file names. Each has a variable 'g1': either an array, or a cell
%          array of arrays (calc_g1_avg.m files)
%   sliceDim: dimension to sum over within each file (e.g. 5 for [x, y, z, frame, slice]); 0 to not sum within a file
%   nWorkers: (optional) number of workers, default 1: one file at a time on this MATLAB, without a pool
%
% Outputs:
%   g1_sum: the sum over all files (and slices), in the class of g1 in the files (single for the vUS data; the
%           originals calc_g1_avg*.m also give single). A cell array if g1 is one. With one worker the files are
%           added in order, exactly as in those scripts; with more workers the order differs, which changes the
%           result by about 1e-7 (relative)

    if nargin < 3 || isempty(nWorkers), nWorkers = 1; end
    files = cellstr(files(:));
    nf = numel(files);
    nWorkers = max(1, min(nWorkers, nf));

    % Progress: parallel workers cannot display anything themselves
    q = [];
    if nWorkers > 1
        try
            pool = gcp('nocreate');
            if isempty(pool) || pool.NumWorkers < nWorkers
                if ~isempty(pool), delete(pool), end
                pool = parpool('Processes', nWorkers);
            end
            q = parallel.pool.DataQueue;
            afterEach(q, @(info) fprintf('Loaded %s\n', info));
        catch err % no Parallel Computing Toolbox, or the pool won't start: load one file at a time
            warning('sumG1Files:pool', 'No parallel pool, so this will be slower: %s', err.message)
            nWorkers = 1;
        end
    end

    if nWorkers == 1
        g1_sum = sumShare(files, sliceDim, []);
        return
    end

    % Interleaved shares, so all workers read from the same region of the drive
    shares = cell(nWorkers, 1);
    for k = 1:nWorkers, shares{k} = files(k:nWorkers:nf); end
    partial = cell(nWorkers, 1);
    parfor k = 1:nWorkers
        partial{k} = sumShare(shares{k}, sliceDim, q);
    end

    g1_sum = partial{1};
    for k = 2:nWorkers
        g1_sum = addSums(g1_sum, partial{k});
        partial{k} = [];
    end
end

function total = sumShare(files, sliceDim, q)
% Load and sum a list of files, one at a time
    total = [];
    for k = 1:numel(files)
        S = load(files{k}, 'g1');
        s = sliceSum(S.g1, sliceDim);
        S = []; %#ok<NASGU> free the file's g1 before the next load
        if isempty(total), total = s; else, total = addSums(total, s); end
        msg = sprintf('%s', files{k});
        if isempty(q), fprintf('Loaded %s\n', msg), else, send(q, msg), end
    end
end

function s = sliceSum(g1, sliceDim)
    if iscell(g1)
        s = cellfun(@(x) sliceSum(x, sliceDim), g1, 'UniformOutput', false);
    else
        if sliceDim > 0, g1 = sum(g1, sliceDim); end
        s = g1;
    end
end

function a = addSums(a, b)
    if iscell(a)
        for j = 1:numel(a), a{j} = a{j} + b{j}; end
    else
        a = a + b;
    end
end
