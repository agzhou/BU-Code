slicesPerBlock = 10;
blocksToUse = 1;
% V_RCA_block = zeros([size(g1_avg), chunksPerBlock]);

% for ci = 1:chunksPerBlock
%     load([PDpath, 'fit_results_chunk-', num2str(ci)])

% [VT_SG, VT_RCA, CT_C] = loadVUSTimeseries(PDpath, 1:numel(blocksToUse)*slicesPerBlock);

test = cell(1, slicesPerBlock);
for si = 1:slicesPerBlock
    % test{si} = VT_RCA(:, :, :, si);
    test{si} = g1_block(:, :, :, :, si);
end
