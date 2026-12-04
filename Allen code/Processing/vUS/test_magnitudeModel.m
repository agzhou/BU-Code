%% Description:
%   Self-contained check of magnitudeModel.m (no data files needed), for the single-Gaussian (SG) and
%   RCA-PSF batched g1 models:
%     1. magnitudeModel output == abs(model), with one and with two outputs
%     2. analytic Jacobian vs. central finite differences of abs(model) (model called with ONE output, so
%        the finite differences share no code with the analytic Jacobian)
%     3. fitBatchedLM on noisy |g1|: analytic Jacobian vs. fitBatchedLM's own forward differences
%     4. recovery of known parameters from |g1|, noise-free and noisy, for low-axial-velocity voxels
%        (|v_zgp| < 0.1 v). |g1| is identical for +v_zgp and -v_zgp, so only |v_zgp| can be compared.
%        The parameter errors are REPORTED; the pass bar is on how well |g1| itself is fitted
%   Prints PASS/FAIL per check.

rng(1);
k0 = 2*pi/(1540/13.6e6);                        % 13.6 MHz, c = 1540 m/s
frameRate = 2500; nTau = 60; tau = (0:nTau-1)'/frameRate; t1i = 2;
[s, w] = gaussLegendre01(48);
sigma_SG  = [95.39, 95.39, 40.53]*1e-6;         % 9 x 2 angles from -4 to 4 deg (main_vUS_3D_LE.m)
sigma_RCA = [37.36, 321.84, 40.53]*1e-6;

M(1).name = 'SG';  M(1).iz = 2;
M(1).base = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), k0, sigma_SG, s, w);
M(1).lb = [0, -50e-3, 0, 0, 2, 0];              M(1).ub = [353e-3, 50e-3, 1, 1, 3, 1];
M(1).xscale = [1e-2 1e-2 1 1 1 1];
M(2).name = 'RCA'; M(2).iz = 3;
M(2).base = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), k0, sigma_RCA, s, w);
M(2).lb = [0, 0, -50e-3, 0, 0, 2, 0];           M(2).ub = [250e-3, 250e-3, 50e-3, 1, 1, 3, 1];
M(2).xscale = [1e-2 1e-2 1e-2 1 1 1 1];

ok = true;
for m = 1:numel(M)
    base = M(m).base;  iz = M(m).iz;  nP = numel(M(m).lb);
    mag = @(X, cols) magnitudeModel(base, X, cols);
    fprintf('\n===== %s model =====\n', M(m).name);

    %% 1. Values
    nV = 200;
    truth = randomTruth(nV, M(m).name);
    cols = (1:nTau)';
    Yc = base(truth.', cols);
    A1 = mag(truth.', cols);
    [A2, JA] = mag(truth.', cols);
    d = max([max(abs(A1 - abs(Yc)), [], 'all'), max(abs(A2 - abs(Yc)), [], 'all')]);
    ok1 = d < 1e-12 && isreal(A1) && isreal(JA) && isequal(size(JA), [nTau nP nV]);
    fprintf('1. max| magnitudeModel - abs(model) | = %.2e -> %s\n', d, passfail(ok1));

    %% 2. Jacobian vs. central finite differences
    nChk = 10;  Xc = truth(1:nChk, :).';
    [~, Ja] = mag(Xc, cols);
    worst = 0;
    for p = 1:nP
        h = 1e-6 * M(m).xscale(p);
        dx = zeros(nP, 1);  dx(p) = h;
        fd = (abs(base(Xc + dx, cols)) - abs(base(Xc - dx, cols))) / (2*h);
        an = reshape(Ja(:, p, :), nTau, nChk);
        worst = max(worst, max(abs(an - fd), [], 'all') / max(abs(fd), [], 'all'));
    end
    ok2 = worst < 1e-5;
    fprintf('2. Jacobian: worst error relative to the column maximum = %.2e -> %s\n', worst, passfail(ok2));

    %% 3. and 4. Fits to |g1|
    Y = base(truth.', cols);
    clean = abs(Y).';                                                   % [nV, nTau]
    noisy = abs(Y + 0.02*(randn(nTau, nV) + 1i*randn(nTau, nV))/sqrt(2)).';

    Vz0 = truth(:, iz) + 1e-3*randn(nV, 1);
    common = [ones(nV,1), zeros(nV,1), 2.5*ones(nV,1), 0.7*ones(nV,1)];
    vt0 = 5e-3*ones(nV, nP - 5);                                        % 1 (SG) or 2 (RCA) transverse components
    x0 = [vt0, Vz0, common];
    win = 40*ones(nV, 1);
    % maxIter 1000 (default 300): |g1| fits have flatter cost valleys than complex fits and converge slowly
    optsA = struct('window', win, 't1i', t1i, 'jacobian', 'analytic', 'xscale', M(m).xscale, 'maxIter', 1000);
    optsF = optsA;  optsF.jacobian = 'forward';

    tic;  [xA, costA, ~, convA] = fitBatchedLM(mag, x0, noisy, M(m).lb, M(m).ub, optsA);  tA = toc;
    tic;  [~,  costF, ~, convF] = fitBatchedLM(mag, x0, noisy, M(m).lb, M(m).ub, optsF);  tF = toc;
    ratio = costA ./ costF;
    ok3 = abs(median(ratio) - 1) < 1e-3 && mean(convA) >= 0.95;
    fprintf(['3. analytic vs. forward differences: converged %.1f%% / %.1f%% | cost ratio median %.6f, analytic worse by >1%% in %d,\n' ...
             '   better in %d (of %d) | %.2f s / %.2f s -> %s\n'], ...
             100*mean(convA), 100*mean(convF), median(ratio), sum(ratio > 1.01), sum(ratio < 0.99), nV, tA, tF, passfail(ok3));

    [xC, costC, ~, convC] = fitBatchedLM(mag, x0, clean, M(m).lb, M(m).ub, optsA);
    rmsC = sqrt(costC / numel(t1i:40));
    ok4 = median(rmsC) < 1e-3;
    fprintf('4. recovery of low-|v_zgp| voxels from |g1| -> %s (needs median noise-free RMS residual < 1e-3)\n', passfail(ok4));
    fprintf('   noise-free: converged %.1f%%, median RMS residual %.1e, 90th percentile %.1e\n', 100*mean(convC), median(rmsC), prctile90(rmsC));
    reportErrors('noise-free', xC, truth, iz);
    reportErrors('noisy     ', xA, truth, iz);
    noisyC = (Y + 0.02*(randn(nTau, nV) + 1i*randn(nTau, nV))/sqrt(2)).';   % complex data, same noise level
    xRef = fitBatchedLM(base, x0, noisyC, M(m).lb, M(m).ub, optsA);
    reportErrors('for reference, noisy COMPLEX fit', xRef, truth, iz);

    ok = ok && ok1 && ok2 && ok3 && ok4;
end

fprintf('\n');
if ok, fprintf('All checks passed.\n'); else, warning('One or more checks failed -- inspect before use.'); end

%% Local functions
function X = randomTruth(nV, name)
% Random parameter sets [nV, nP] with |v_zgp| < 0.1 * total speed (the low-axial-velocity case)
    vt = (3 + 17*rand(nV,1))*1e-3;                             % transverse speed, 3 to 20 mm/s
    vz = 0.099*vt.*(2*rand(nV,1) - 1);
    rest = [0.5 + 0.35*rand(nV,1), 0.15*rand(nV,1), 2 + rand(nV,1), 0.3 + 0.6*rand(nV,1)];  % F, DC, k, a
    if strcmp(name, 'SG')
        X = [vt, vz, rest];
    else
        phi = (pi/2)*rand(nV,1);
        X = [vt.*cos(phi), vt.*sin(phi), vz, rest];
    end
end

function reportErrors(label, x, truth, iz)
    vt  = sqrt(sum(x(:, 1:iz-1).^2, 2));  vtT = sqrt(sum(truth(:, 1:iz-1).^2, 2));
    fprintf('   %s median errors: transverse speed %.2f mm/s | |v_zgp| %.2f mm/s | F %.3f | DC %.3f\n', label, ...
        1e3*median(abs(vt - vtT)), 1e3*median(abs(abs(x(:,iz)) - abs(truth(:,iz)))), ...
        median(abs(x(:,iz+1) - truth(:,iz+1))), median(abs(x(:,iz+2) - truth(:,iz+2))));
end

function p = prctile90(v)
    v = sort(v(:));  p = v(max(1, round(0.9*numel(v))));
end

function str = passfail(tf)
    if tf, str = 'PASS'; else, str = 'FAIL'; end
end
