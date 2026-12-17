map = squeeze(abs(g1_avg{3}(:, :, 2)));
figure; imagesc(map); colormap turbo

%%
test = map > 0.15;
figure; imagesc(test)