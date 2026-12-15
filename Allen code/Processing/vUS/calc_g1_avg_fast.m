%% Same as calc_g1_avg.m (needs savepath, startFile and endFile, as there), but the first file is no longer loaded twice, and
% the files can be loaded in parallel (see sumG1Files.m and numWorkers below). Saves the same g1_avg.mat

numWorkers = 1; % One file at a time. From a hard drive this is fastest, since the drive is the limit
% numWorkers = 4; % Files loaded in parallel: faster only if the files are on an SSD or already in memory. Each worker needs room for a whole file in memory

files = arrayfun(@(filenum) [savepath, 'fUSdata-', num2str(filenum), '.mat'], startFile:endFile, 'UniformOutput', false);

tic
g1_sum = sumG1Files(files, 0, numWorkers); % Cell array, as g1 in the files
toc

g1_avg = cell(size(g1_sum));
for j = 1:numel(g1_sum)
    g1_avg{j} = g1_sum{j}./(endFile - startFile + 1);
end

save([savepath, 'g1_avg.mat'], 'g1_avg', '-v7.3')

% pixelTimeseriesGUI(g1_avg{3}, abs(g1_avg{3}(:, :, 2)), 'ComplexMode', 'abs', 'Colormap', 'turbo')
