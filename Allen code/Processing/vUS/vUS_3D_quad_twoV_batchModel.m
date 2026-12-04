function [Y, J] = vUS_3D_quad_twoV_batchModel(X, tau, k0, sigma, s, w)
%% Description:
%   Two-velocity version of vUS_3D_quad_batchModel.m: the sum of two flow components in one voxel, each with its
%   own transverse speed, axial speed and fraction, and with a shared profile shape (k, a) and DC:
%       g1 = DC + F1*g(v_t1, v_z1) + F2*g(v_t2, v_z2)
%   where g is the single-velocity model with F = 1 and DC = 0. Same plug-in form for fitBatchedLM.m:
%       model = @(X, cols) vUS_3D_quad_twoV_batchModel(X, tau(cols), k0, sigma, s, w);
%
%   The two components are interchangeable, so after fitting, sort them (e.g. by hypot(v_t, v_z)) to call one
%   "fast" and one "slow". With a 30 ms lag window, a component below a few mm/s hardly decays and cannot be told
%   apart from DC. Exploratory model: check that its parameters are determined by the data before using them.
%
% Inputs:
%   X: [9, Bc] parameters in PHYSICAL units, order [v_t1, v_z1, F1, v_t2, v_z2, F2, DC, k, a]
%   tau, k0, sigma, s, w: as in vUS_3D_quad_batchModel.m
%
% Outputs:
%   Y: [L, Bc] complex g1 model
%   J: [L, 9, Bc] complex Jacobian dY/dX in physical units (only computed if requested)

    Bc = size(X, 2);
    X1 = [X(1:3, :); zeros(1, Bc, 'like', X); X(8:9, :)];   % component 1, without DC
    X2 = [X(4:7, :); X(8:9, :)];                            % component 2, carries the DC

    if nargout < 2
        Y = vUS_3D_quad_batchModel(X1, tau, k0, sigma, s, w) + vUS_3D_quad_batchModel(X2, tau, k0, sigma, s, w);
        return
    end

    [Y1, J1] = vUS_3D_quad_batchModel(X1, tau, k0, sigma, s, w);
    [Y2, J2] = vUS_3D_quad_batchModel(X2, tau, k0, sigma, s, w);
    Y = Y1 + Y2;
    J = cat(2, J1(:, 1:3, :), J2(:, 1:4, :), J1(:, 5:6, :) + J2(:, 5:6, :));
end
