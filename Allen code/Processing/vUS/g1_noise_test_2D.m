g1n = cell(1, numFiles);
g1p = cell(1, numFiles);
g1a = cell(1, numFiles);
for fi = 1:numFiles
    disp(fi)
    load([PDpath, 'fUSdata-', num2str(fi)], 'g1')
    g1n{fi} = g1{1};
    g1p{fi} = g1{2};
    g1a{fi} = g1{3};
end

%% Bartlett's test
n = 20; % Samples per "population"
k = numFiles; % Number of "populations"

data = zeros(size(g1a{1}, length(size(g1a{1}))), k); % Singel voxel test
for j = 1:k
    data(:, j) = g1p{j}(66, 57, :);
end

N = n*k;
Sp_sq = 1/(N-k) .* sum((n-1) .* var(data, 1), 2);
X_sq = ( (N - k).*log(Sp_sq) - sum((n-1) .* log(var(data, 1)), 2) ) ./ ...
       ( 1 + 1/(3*(k-1)) .* sum( 1/(n-1) - 1/(N-k), 2 ) );

dof = k - 1;
x = 0:0.2:15; X_sq_dist = chi2cdf(x, dof); figure; plot(x, X_sq_dist)
p = 1 - chi2cdf(X_sq, dof)