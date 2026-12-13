function [x, cost, iters, converged, stats] = fitVusMex(modelName, x0, data, lb, ub, opts, tau, k0, sigma, s, w, nThreads)
%% Description:
%   Fit the vUS g1 model to many voxels with the compiled CPU solver vus_fit_mex (build it once with
%   build_vus_fit_mex.m). Same problem, bounds, window, scaling and Levenberg-Marquardt rules as
%   fitBatchedLM.m with vUS_3D_quad_batchModel.m / vUS_3D_quad_RCA_xy_batchModel.m /
%   vUS_3D_combined_batchModel.m, so the outputs and the opts struct are interchangeable with fitBatchedLM's. Much faster, because each voxel stops on
%   its own and the model is advanced from lag to lag by multiplication (see vus_fit_mex.cpp).
%
%   Example (replaces fitBatchedLM for the RCA model):
%       [x, cost, iters, conv] = fitVusMex('RCA', x0, g1_exp(vi, :), lb, ub, opts, tau, PP.k0, sigma_RCA, s, w);
%
% Inputs:
%   modelName: 'SG'  (single Gaussian), parameters [v_tgp, v_zgp, F, DC, k, a]
%              'RCA' (RCA-specific PSF), parameters [v_xgp, v_ygp, v_zgp, F, DC, k, a]
%              'C'   (combined parameter), parameters [C, v_zgp, F, DC]; sigma, s, w are not needed ([])
%   x0: [nVox, nP] or [1, nP] initial guess, physical units
%   data: [nVox, nT] complex g1, one row per voxel, column j at lag tau(j)
%   lb, ub: [nVox, nP] or [1, nP] bounds (NaN = unbounded). lb = ub fixes a parameter
%   opts: struct as for fitBatchedLM ([] for defaults). Used: window ([] or [nVox, 1] last sample index),
%       t1i, xscale, tol (1e-10), maxIter (300), lam0 (1), stepCap (scalar, 0.5).
%       Ignored, as they do not apply here: jacobian, precision, useGPU, chunkSize.
%       Not supported (error): weights, logical window masks
%   tau: lags [s]; must start at 0 and be uniformly spaced
%   k0: wavenumber [rad/m]
%   sigma: [sigma_x, sigma_y, sigma_z] for 'SG' (sigma_x = sigma_y), [narrow, wide, axial] for 'RCA' [m]
%   s, w: quadrature nodes and weights from gaussLegendre01(N), N = 16, 32, 48 or 64
%   nThreads: (optional) CPU threads, default maxNumCompThreads
%
% Outputs:
%   x: [nVox, nP] fitted parameters;  cost: [nVox, 1] sum of squared residuals over the window
%   iters: [nVox, 1];  converged: [nVox, 1] logical
%   stats: (optional) fit quality of x over ALL lags from t1i to the last data column (not just the fit
%       window), as calcR2.m / calcR2_adj.m / calcAIC.m give for the model curve: struct with fields
%       R2, R2_adj, AIC, SSres ([nVox, 1], same class as data), using p = nP
%   Voxels with an empty window or a non-finite model at the start point return x0, cost = NaN.
%
%   Limits compared with fitBatchedLM: only these three models, complex data only (no abs(g1) fits),
%   SG and RCA models evaluated in single precision (C in double), CPU with AVX-512 required.

    if exist('vus_fit_mex', 'file') ~= 3
        error('fitVusMex:notBuilt', 'vus_fit_mex is not compiled. Run build_vus_fit_mex once.')
    end
    switch upper(char(modelName))
        case 'SG'
            model = 1;  nP = 6;
            if sigma(1) ~= sigma(2), error('fitVusMex:sigma', 'For ''SG'', sigma_x and sigma_y must be equal.'), end
        case 'RCA'
            model = 2;  nP = 7;
        case 'C'
            model = 3;  nP = 4;  sigma = [0 0 0];  s = [];  w = [];
        otherwise
            error('fitVusMex:model', 'modelName must be ''SG'', ''RCA'' or ''C''.')
    end
    if nargin < 12 || isempty(nThreads), nThreads = maxNumCompThreads; end

    o = struct('window', [], 't1i', 1, 'xscale', [], 'tol', 1e-10, 'maxIter', 300, 'lam0', 1, 'stepCap', 0.5);
    ignored = {'jacobian', 'precision', 'useGPU', 'chunkSize'};
    if ~isempty(opts)
        fn = fieldnames(opts);
        for i = 1:numel(fn)
            if isfield(o, fn{i}), o.(fn{i}) = opts.(fn{i});
            elseif ~any(strcmp(fn{i}, ignored)), error('fitVusMex:option', 'Option "%s" is not supported.', fn{i})
            end
        end
    end
    if isempty(o.tol), o.tol = 1e-10; end

    if ~ismatrix(data) || isreal(data), error('fitVusMex:data', 'data must be a complex [nVox x nT] matrix.'), end
    [n, nT] = size(data);
    tau = double(tau(:));
    if numel(tau) < nT, error('fitVusMex:tau', 'tau needs at least one lag per data column.'), end
    dt = tau(2) - tau(1);
    if abs(tau(1)) > 1e-9*dt || any(abs(diff(tau(1:nT)) - dt) > 1e-6*dt)
        error('fitVusMex:tau', 'tau must start at 0 and be uniformly spaced.')
    end

    x0 = perVoxel(x0, n, nP, 'x0');
    if any(~isfinite(x0(:))), error('fitVusMex:x0', 'x0 must be finite.'), end
    lb = perVoxel(lb, n, nP, 'lb');  lb(isnan(lb)) = -Inf;
    ub = perVoxel(ub, n, nP, 'ub');  ub(isnan(ub)) = Inf;
    if any(lb(:) > ub(:)) || any(lb(:) == Inf) || any(ub(:) == -Inf), error('fitVusMex:bounds', 'Need lb <= ub, lb < Inf and ub > -Inf.'), end

    xscale = double(o.xscale(:)).';
    if isempty(xscale)                                          % same automatic scale as fitBatchedLM
        xscale = ones(1, nP);
        for j = 1:nP
            a0 = abs(x0(:, j));  a0 = a0(a0 > 0);
            wd = ub(:, j) - lb(:, j);  wd = wd(isfinite(wd) & wd > 0);
            if ~isempty(a0), xscale(j) = median(a0); elseif ~isempty(wd), xscale(j) = median(wd); end
        end
    end
    if numel(xscale) ~= nP || any(~isfinite(xscale)) || any(xscale <= 0), error('fitVusMex:xscale', 'xscale must be a positive [1 x %d] vector.', nP), end
    if ~isscalar(o.stepCap) || ~(o.stepCap > 0), error('fitVusMex:stepCap', 'stepCap must be a positive scalar.'), end
    if ~(isscalar(o.t1i) && o.t1i >= 1 && o.t1i <= nT && o.t1i == floor(o.t1i)), error('fitVusMex:t1i', 'opts.t1i must be an integer in 1..nT.'), end

    if isempty(o.window)
        last = nT*ones(n, 1);
    else
        if islogical(o.window) || numel(o.window) ~= n || any(~isfinite(o.window(:)))
            error('fitVusMex:window', 'opts.window must be [] or one last-sample index per voxel (%d).', n)
        end
        last = min(floor(double(o.window(:))), nT);
    end
    if any(last < o.t1i), warning('fitVusMex:emptyWindow', '%d voxel(s) have an empty fit window and are not fitted.', nnz(last < o.t1i)), end

    data = single(data);
    in = {model, x0, real(data), imag(data), lb, ub, xscale, last, double(o.t1i), dt, double(k0), double(sigma(:)), ...
        single(s(:)), single(w(:)), [double(o.maxIter), double(o.tol), double(o.lam0), double(o.stepCap), double(nThreads)]};
    if nargout < 5
        [x, cost, iters, conv] = vus_fit_mex(in{:});
    else
        [x, cost, iters, conv, ssAll] = vus_fit_mex(in{:});
        d = data(:, o.t1i:nT);
        nLag = size(d, 2);
        ssTot = sum(abs(d - mean(d, 2)).^2, 2);
        ssRes = cast(ssAll, 'like', ssTot);
        stats = struct('R2', 1 - ssRes./ssTot, 'R2_adj', 1 - (nLag-1)/(nLag-nP).*ssRes./ssTot, ...
            'AIC', nLag.*log(ssRes./nLag) + 2*nP, 'SSres', ssRes);
    end
    converged = logical(conv);
end

function M = perVoxel(v, n, nP, name)
% [] is not allowed; [1, nP] is repeated for every voxel
    if ~ismatrix(v) || size(v, 2) ~= nP || ~(size(v, 1) == 1 || size(v, 1) == n)
        error('fitVusMex:size', '%s must be [1 x %d] or [%d x %d], got %s.', name, nP, n, nP, mat2str(size(v)))
    end
    M = full(double(gather(v)));
    if size(M, 1) == 1, M = repmat(M, n, 1); end
end
