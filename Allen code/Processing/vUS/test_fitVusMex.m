% Check fitVusMex (compiled solver) against fitBatchedLM with the MATLAB models on synthetic voxels.
% Run from the vUS folder after build_vus_fit_mex. CPU only.
rng(1);
nVox = 1000;
fs = 1968.5;  nT = 99;  tau = (0:nT-1)/fs;
k0 = 2*pi/(1540/13.6e6);
sigma_SG = [95.39, 95.39, 40.53]*1e-6;
sigma_RCA = [37.36, 321.84, 40.53]*1e-6;
[s, w] = gaussLegendre01(48);
u = @(lo, hi) lo + (hi - lo).*rand(nVox, 1);
noise = 0.01;
allOk = true;

% "SG2D" is the 2D script's model (vUS_2D_quad_batchModel, sigma = [sigma_x, sigma_z]); it runs through the MEX's SG model
% with sigma = [sigma_x, sigma_x, sigma_z]
sigma_2D = [95.39, 40.53]*1e-6;
for name = ["SG" "SG2D" "RCA" "C"]
    mexName = name;
    if name == "SG" || name == "SG2D"
        truth = [u(2e-3, 30e-3), u(-20e-3, 20e-3), u(0.6, 0.95), u(0, 0.1), u(2.1, 2.9), u(0.3, 0.9)];
        sigma = sigma_SG;  iv = 1:2;
        model = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), k0, sigma, s, w);
        if name == "SG2D"
            sigma = [sigma_2D(1) sigma_2D(1) sigma_2D(2)];  mexName = "SG";
            model = @(X, cols) vUS_2D_quad_batchModel(X, tau(cols), k0, sigma_2D, s, w);
        end
        x0 = [5e-3*ones(nVox,1), zeros(nVox,1), ones(nVox,1), zeros(nVox,1), 2.5*ones(nVox,1), 0.7*ones(nVox,1)];
        lb = [0 -50e-3 0 0 2 0];  ub = [250e-3 50e-3 1 1 3 1];  xs = [1e-2 1e-2 1 1 1 1];
    elseif name == "RCA"
        truth = [u(2e-3, 30e-3), u(2e-3, 30e-3), u(-20e-3, 20e-3), u(0.6, 0.95), u(0, 0.1), u(2.1, 2.9), u(0.3, 0.9)];
        sigma = sigma_RCA;  iv = 1:3;
        model = @(X, cols) vUS_3D_quad_RCA_xy_batchModel(X, tau(cols), k0, sigma, s, w);
        x0 = [5e-3*ones(nVox,1), 3e-3*ones(nVox,1), zeros(nVox,1), ones(nVox,1), zeros(nVox,1), 2.5*ones(nVox,1), 0.7*ones(nVox,1)];
        lb = [0 0 -50e-3 0 0 2 0];  ub = [250e-3 250e-3 50e-3 1 1 3 1];  xs = [1e-2 1e-2 1e-2 1 1 1 1];
    else                                                               % combined model [C, v_zgp, F, DC]
        truth = [u(100, 3000), u(-20e-3, 20e-3), u(0.6, 0.95), u(0, 0.1)];
        sigma = [];  iv = 2;
        model = @(X, cols) vUS_3D_combined_batchModel(X, tau(cols), k0);
        x0 = [500*ones(nVox,1), zeros(nVox,1), ones(nVox,1), zeros(nVox,1)];
        lb = [0 -50e-3 0 0];  ub = [Inf 50e-3 1 1];  xs = [500 1e-2 1 1];
    end
    iz = iv(end);
    x0(:, iz) = truth(:, iz) + 1e-3*randn(nVox, 1);                     % v_zgp start near the truth, as findVzPhaseDiff does
    data = model(truth.', 1:nT).';
    data = data + noise*(randn(nVox, nT) + 1i*randn(nVox, nT));
    opts = struct('window', randi([20 72], nVox, 1), 't1i', 2, 'jacobian', 'analytic', 'xscale', xs);

    % Case 1: all parameters free (the superframe-average fit). Case 2: F, k, a fixed (the per-superframe loop)
    for fixed = [false true]
        LB = repmat(lb, nVox, 1);  UB = repmat(ub, nVox, 1);
        if fixed
            if name == "C", j = 3; else, j = [numel(iv)+1, numel(lb)-1, numel(lb)]; end   % F (and k, a)
            LB(:, j) = truth(:, j);  UB(:, j) = truth(:, j);
        end
        tic; [xa, ca] = fitBatchedLM(model, x0, data, LB, UB, opts); ta = toc;
        tic; [xm, cm, ~, ~, st] = fitVusMex(mexName, x0, data, LB, UB, opts, tau, k0, sigma, s, w); tm = toc;
        % fit metrics against calcR2 / calcR2_adj / calcAIC on the MATLAB model curve of the same parameters
        m = 2:nT;  Ym = model(xm.', 1:nT).';  p = size(xm, 2);
        errR2  = max(abs(st.R2 - calcR2(Ym(:, m), data(:, m), 2)));
        errAdj = max(abs(st.R2_adj - calcR2_adj(Ym(:, m), data(:, m), 2, p)));
        errAIC = max(abs(st.AIC - calcAIC(Ym(:, m), data(:, m), 2, p)));
        % SG/RCA curves are single precision in the MEX (lag-to-lag multiplication), so allow for round-off.
        % AIC differences only matter at about 2 and above
        okStats = errR2 < 1e-4 && errAdj < 1e-4 && errAIC < 0.05;
        allOk = allOk && okStats;
        fprintf('%-3s metrics vs MATLAB: max error R2 %.1e, R2_adj %.1e, AIC %.1e | %s\n', name, errR2, errAdj, errAIC, ...
            string(subsref({'FAIL', 'ok'}, substruct('{}', {okStats+1}))));
        dv = 1e3*abs(sqrt(sum(xm(:,iv).^2, 2)) - sqrt(sum(xa(:,iv).^2, 2)));      % total speed (|v_zgp| for C)
        worse = 100*mean(cm > 1.01*ca);  better = 100*mean(cm < 0.99*ca);
        ok = median(dv) < 0.05 && worse < 3;
        allOk = allOk && ok;
        fprintf('%-3s %-13s fitBatchedLM %5.2f s, MEX %5.2f s | total speed diff: median %.2g, p99 %.2g mm/s | MEX cost >1%% worse %.1f%%, better %.1f%% | %s\n', ...
            name, string(subsref({'all free', 'F,k,a fixed'}, substruct('{}', {fixed+1}))), ta, tm, median(dv), prctile(dv, 99), worse, better, ...
            string(subsref({'FAIL', 'ok'}, substruct('{}', {ok+1}))));
    end
end

% Edge cases: empty window returns x0 with cost NaN; a fully fixed voxel stays put
x0e = [5e-3 1e-3 0.8 0 2.5 0.7];
w0 = warning('off', 'fitVusMex:emptyWindow');
[xe, ce, ~, cve] = fitVusMex('SG', x0e, data(1,:), x0e - 1, x0e + 1, struct('window', 1, 't1i', 2), tau, k0, sigma_SG, s, w);
warning(w0);
ok = isequal(xe, x0e) && isnan(ce) && ~cve;
[xf, cf] = fitVusMex('SG', x0e, data(1,:), x0e, x0e, struct('t1i', 2), tau, k0, sigma_SG, s, w);
ok = ok && max(abs(xf - x0e)) < 1e-12 && isfinite(cf);
allOk = allOk && ok;
fprintf('edge cases %s\n', string(subsref({'FAIL', 'ok'}, substruct('{}', {ok+1}))));
assert(allOk, 'test_fitVusMex: at least one check failed')
disp('test_fitVusMex passed')
