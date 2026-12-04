function [A, JA] = magnitudeModel(model, X, varargin)
%% Description:
%   Magnitude-only version of any complex batched g1 model, with its analytic Jacobian, in the plug-in
%   form fitBatchedLM.m expects:
%       base  = @(X, cols) vUS_3D_quad_batchModel(X, tau(cols), k0, sigma, s, w);   % complex [Y, J]
%       model = @(X, cols) magnitudeModel(base, X, cols);                           % real [|Y|, d|Y|/dX]
%       [x, cost] = fitBatchedLM(model, x0, abs(g1_exp(vi, :)), lb, ub, opts);
%   The data given to the fit must be abs(g1) too. Works unchanged with vUS_3D_quad_batchModel.m,
%   vUS_3D_quad_RCA_xy_batchModel.m and vUS_3D_combined_batchModel.m.
%
%   Chain rule on A = |Y| = sqrt(Y conj(Y)):
%       dA/dp = real( conj(Y)./|Y| .* dY/dp )
%   Where Y = 0 exactly, |Y| is not differentiable and the derivative returned is 0.
%
% Inputs:
%   model: function handle, [Y, J] = model(X, varargin{:}), with Y [L, Bc] complex and J [L, nP, Bc] complex.
%       With one output requested here, model is also called with one output, so no Jacobian is formed
%   X: [nP, Bc] parameters
%   varargin: passed through to model (cols, and ids if the model takes it)
%
% Outputs:
%   A: [L, Bc] real, |Y|
%   JA: [L, nP, Bc] real Jacobian dA/dX (only computed if requested)

    if nargout < 2
        A = abs(model(X, varargin{:}));
        return
    end

    [Y, J] = model(X, varargin{:});
    A = abs(Y);
    U = conj(Y) ./ max(A, realmin('like', A));            % unit phasor conj(Y)/|Y| (0 where Y = 0)
    JA = real(reshape(U, size(J, 1), 1, size(J, 3)) .* J);
end
