% Description: Step through detected vessels and view each one in 3D
%
%   vesselBrowserGUI(vessels, vol) shows the vessels in the struct array from
%   extractVessels3D.m (or vesselAngle3D.m) on top of the structural volume
%   vol [n1, n2, n3] (e.g. CBVA) they were extracted from.
%
%   vesselBrowserGUI(..., 'Coords', {x_mm, y_mm, z_mm}) sets the coordinates
%   [mm] of dims 1, 2, 3 (default: voxel indices)
%   vesselBrowserGUI(..., 'Gamma', g) sets the display compression (default 0.4)
%
%   h = vesselBrowserGUI(...) returns the figure handle and h.select(k)
%
% Controls: click a table row, a vessel in the 3D view, the Previous/Next
% buttons or the left/right arrow keys. The filters and sort order change
% which vessels are listed.
% 3D view: drag to rotate, scroll to zoom, double-click to restore the
% starting view. The mouse is handled here rather than by MATLAB's built-in
% axes interactions, which switch off when graphics objects or the figure have
% their own mouse callbacks.
%
% Layout: table (left), 3D view (top center), slab projections around the
% vessel (right), intensity along the vessel (bottom right). The bottom center
% panel (h.phasePanel) is reserved for the LFO phase along the vessel over
% time: vessels(k).lumenIdx / .lumenArcMm give the voxels and their positions
% along the vessel, and h.tube (a surf along the centerline, one ring of
% vertices per h.tubeArcMm entry) can be recolored by phase.
function h = vesselBrowserGUI(vessels, vol, varargin)

    p = inputParser;
    addParameter(p, 'Coords', {});
    % addParameter(p, 'Gamma', 0.4);
    addParameter(p, 'Gamma', 1);
    parse(p, varargin{:});

    if isempty(vessels)
        error('vesselBrowserGUI:noVessels', 'The vessels struct is empty.')
    end
    n = size(vol);
    coords = p.Results.Coords;
    if isempty(coords)
        coords = {1:n(1), 1:n(2), 1:n(3)};
        unit = 'voxel';
        radiusUnit = 1.5;
    else
        unit = 'mm';
        radiusUnit = 0.08;
    end
    assert(numel(coords) == 3 && isequal(cellfun(@numel, coords), n(1:3)), ...
        'vesselBrowserGUI:coords', 'Coords must be three vectors matching size(vol).')

    img = max(single(vol), 0) .^ p.Results.Gamma;

    nv = numel(vessels);
    % Per-vessel centerlines in plot coordinates and table values
    paths = cell(nv, 1);
    arcs = cell(nv, 1);
    for k = 1:nv
        if isfield(vessels, 'pathVox')
            v = vessels(k).pathVox;
        else
            v = vessels(k).coordsDim123; % vesselAngle3D output: unordered, in linear index order
        end
        paths{k} = [interp1(1:n(1), coords{1}, v(:, 1), 'linear', 'extrap'), ...
                    interp1(1:n(2), coords{2}, v(:, 2), 'linear', 'extrap'), ...
                    interp1(1:n(3), coords{3}, v(:, 3), 'linear', 'extrap')];
        arcs{k} = [0; cumsum(vecnorm(diff(paths{k}, 1, 1), 2, 2))];
    end
    stats = table((1:nv).', 'VariableNames', {'ID'});
    stats.Length = cellfun(@(a) a(end), arcs);
    stats.Radius = getField('radiusMm');
    stats.Contrast = getField('contrast');
    stats.Straight = getField('straightness');
    stats.Depth = cellfun(@(q) mean(q(:, 3)), paths);
    stats.Elev = getField('elevationDeg');

    colors = lines(7);
    shown = (1:nv).';  % vessel IDs currently listed, in table order
    current = 1;
    syncing = false;   % true while this code changes the table selection

    % ================================ Layout ================================ %
    fig = uifigure('Name', 'Vessel Browser', 'Position', [50, 50, 1500, 880]);
    movegui(fig, 'center')
    main = uigridlayout(fig, [2, 3]);
    main.ColumnWidth = {350, '1.8x', '1x'};
    main.RowHeight = {'2x', '1x'};

    left = uigridlayout(main, [6, 2]);
    left.Layout.Row = [1, 2];
    left.Layout.Column = 1;
    left.Padding = [0, 0, 0, 0];
    left.RowHeight = {22, 22, 22, '1x', 30, 22};

    lbl = uilabel(left, 'Text', ['Min length [', unit, ']']);
    lbl.Layout.Row = 1; lbl.Layout.Column = 1;
    minLenBox = uieditfield(left, 'numeric', 'Value', 0, 'Limits', [0, Inf], 'ValueChangedFcn', @(~, ~) refreshList());
    minLenBox.Layout.Row = 1; minLenBox.Layout.Column = 2;
    lbl = uilabel(left, 'Text', 'Min contrast');
    lbl.Layout.Row = 2; lbl.Layout.Column = 1;
    minConBox = uieditfield(left, 'numeric', 'Value', 0, 'Limits', [0, Inf], 'ValueChangedFcn', @(~, ~) refreshList());
    minConBox.Layout.Row = 2; minConBox.Layout.Column = 2;
    lbl = uilabel(left, 'Text', 'Sort by');
    lbl.Layout.Row = 3; lbl.Layout.Column = 1;
    sortBox = uidropdown(left, 'Items', stats.Properties.VariableNames, 'Value', 'ID', 'ValueChangedFcn', @(~, ~) refreshList());
    sortBox.Layout.Row = 3; sortBox.Layout.Column = 2;

    tbl = uitable(left, 'ColumnName', {'ID', 'Len', 'Rad', 'Contr', 'Str', 'Depth', 'Elev'}, ...
        'ColumnWidth', {34, 42, 42, 46, 40, 48, 40}, 'RowName', {}, ...
        'ColumnFormat', {'numeric', 'bank', 'bank', 'bank', 'bank', 'bank', 'numeric'}, ...
        'Tooltip', 'Len, Rad, Depth: length, apparent radius, mean depth. Contr: centerline / local mean intensity. Str: straightness. Elev: angle out of the x-y plane [deg]', ...
        'SelectionType', 'row', 'Multiselect', 'off', 'SelectionChangedFcn', @onTableSelect);
    tbl.Layout.Row = 4; tbl.Layout.Column = [1, 2];

    prevBtn = uibutton(left, 'Text', '< Previous', 'ButtonPushedFcn', @(~, ~) step(-1));
    prevBtn.Layout.Row = 5; prevBtn.Layout.Column = 1;
    nextBtn = uibutton(left, 'Text', 'Next >', 'ButtonPushedFcn', @(~, ~) step(1));
    nextBtn.Layout.Row = 5; nextBtn.Layout.Column = 2;
    countLabel = uilabel(left, 'Text', '');
    countLabel.Layout.Row = 6; countLabel.Layout.Column = [1, 2];

    % ---- 3D view ----
    view3 = uigridlayout(main, [2, 4]);
    view3.Layout.Row = 1;
    view3.Layout.Column = 2;
    view3.Padding = [0, 0, 0, 0];
    view3.RowHeight = {22, '1x'};
    view3.ColumnWidth = {'1x', '1x', '1x', '1x'};
    allBox = uicheckbox(view3, 'Text', 'Other vessels', 'Value', true, 'ValueChangedFcn', @(~, ~) updateVisibility());
    mipBox = uicheckbox(view3, 'Text', 'Projections on walls', 'Value', true, 'ValueChangedFcn', @(~, ~) updateVisibility());
    zoomBox = uicheckbox(view3, 'Text', 'Zoom to vessel', 'Value', false, 'ValueChangedFcn', @(~, ~) setLimits());
    lumenBox = uicheckbox(view3, 'Text', 'Lumen voxels', 'Value', false, 'ValueChangedFcn', @(~, ~) updateVisibility());
    ax3 = uiaxes(view3);
    ax3.Layout.Row = 2;
    ax3.Layout.Column = [1, 4];
    hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on')
    ax3.ZDir = 'reverse'; % depth increases downward
    ax3.DataAspectRatio = [1, 1, 1];
    defaultView = [-35, 20];
    view(ax3, defaultView)
    ax3.Interactions = [];        % mouse handling is done by the figure callbacks below
    ax3.Toolbar.Visible = 'off';
    xlabel(ax3, ['x [', unit, ']']); ylabel(ax3, ['y [', unit, ']']); zlabel(ax3, ['depth z [', unit, ']'])
    colormap(ax3, turbo)
    cb = colorbar(ax3);
    cb.Title.String = unit; % distance along the vessel

    fullLim = cellfun(@(c) [min(c), max(c)], coords, 'UniformOutput', false);
    wall = drawWalls();

    others = gobjects(nv, 1);
    for k = 1:nv
        others(k) = plot3(ax3, paths{k}(:, 1), paths{k}(:, 2), paths{k}(:, 3), '-', ...
            'Color', [0.6, 0.6, 0.6], 'LineWidth', 1);
    end
    tube = surf(ax3, nan(2), nan(2), nan(2), nan(2), 'EdgeColor', 'none', 'FaceColor', 'interp');
    lumenDots = scatter3(ax3, NaN, NaN, NaN, 8, [0.2, 0.2, 0.2], 'filled', 'MarkerFaceAlpha', 0.35, 'PickableParts', 'none');
    startDot = plot3(ax3, NaN, NaN, NaN, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 7, 'PickableParts', 'none');

    % ---- Slab projections ----
    side = uigridlayout(main, [3, 1]);
    side.Layout.Row = 1;
    side.Layout.Column = 3;
    side.Padding = [0, 0, 0, 0];
    % [horizontal dim, vertical dim, projected dim]
    planes = [1, 3, 2; 2, 3, 1; 1, 2, 3];
    axisNames = {'x', 'y', 'z'};
    slabAx = gobjects(3, 1); slabIm = gobjects(3, 1); slabLine = gobjects(3, 1);
    for q = 1:3
        slabAx(q) = uiaxes(side);
        slabAx(q).Toolbar.Visible = 'off';
        hd = planes(q, 1); vd = planes(q, 2);
        slabIm(q) = imagesc(slabAx(q), coords{hd}([1, end]), coords{vd}([1, end]), zeros(n(vd), n(hd)));
        hold(slabAx(q), 'on')
        slabLine(q) = plot(slabAx(q), NaN, NaN, 'c.-', 'LineWidth', 1.2, 'MarkerSize', 7);
        axis(slabAx(q), 'image')
        % colormap(slabAx(q), hot)
        colormap(slabAx(q), gray)
        xlabel(slabAx(q), axisNames{hd}); ylabel(slabAx(q), axisNames{vd})
    end

    % ---- Reserved for the LFO phase ----
    phasePanel = uipanel(main, 'Title', 'LFO phase along vessel over time (reserved)');
    phasePanel.Layout.Row = 2;
    phasePanel.Layout.Column = 2;
    phaseGrid = uigridlayout(phasePanel, [1, 1]);
    phaseAx = uiaxes(phaseGrid);
    xlabel(phaseAx, 'Time [s]'); ylabel(phaseAx, ['Distance along vessel [', unit, ']'])
    box(phaseAx, 'on')
    phaseText = text(phaseAx, 0.5, 0.5, 'Phase display not implemented yet', 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'Color', [0.5, 0.5, 0.5]);

    % ---- Profile along the vessel ----
    profAx = uiaxes(main);
    profAx.Layout.Row = 2;
    profAx.Layout.Column = 3;
    profLine = plot(profAx, NaN, NaN, 'k', 'LineWidth', 1.2);
    xlabel(profAx, ['Distance along vessel [', unit, ']']); ylabel(profAx, 'Volume intensity')
    title(profAx, 'Intensity along centerline')
    grid(profAx, 'on')

    interpVol = griddedInterpolant(single(vol), 'linear', 'nearest');
    tubeArcMm = []; % distance along the vessel of each ring of the tube surface
    dragStart = [];   % mouse position at the button press on the 3D view [pixels]
    dragView = [];    % view angles at that moment
    dragged = false;  % true once the mouse has moved far enough to count as a drag
    overView = false; % true while the pointer is over the 3D view
    fig.WindowKeyPressFcn = @onKey;
    fig.WindowButtonDownFcn = @onMouseDown;
    fig.WindowButtonMotionFcn = @onMouseMove;
    fig.WindowButtonUpFcn = @onMouseUp;
    fig.WindowScrollWheelFcn = @onScroll;

    refreshList()
    setLimits()
    placeWalls()

    if nargout > 0
        h = struct('fig', fig, 'select', @select, 'phasePanel', phasePanel, 'phaseAx', phaseAx, ...
            'phaseText', phaseText, 'ax3', ax3, 'tube', tube, 'getTubeArc', @getTubeArc, ...
            'getCurrent', @getCurrent);
    end

    % ============================== Functions =============================== %
    % Nested functions (not anonymous ones) so they return the present values
    function a = getTubeArc()
        a = tubeArcMm;
    end

    function k = getCurrent()
        k = current;
    end

    function x = getField(name)
        if isfield(vessels, name)
            x = reshape(double([vessels.(name)]), [], 1);
        else
            x = nan(nv, 1);
        end
    end

    function w = drawWalls()
        % Maximum intensity projections drawn on three faces of the volume box
        % Inverted gray (bright vessels drawn dark) so the colored vessel stands out
        rgb = @(A) repmat(1 - 0.85 * min(max((A - prctile(A(:), 20)) / max(prctile(A(:), 99.5) - prctile(A(:), 20), eps), 0), 1), [1, 1, 3]);
        [A, B] = meshgrid(fullLim{1}, fullLim{2});
        w(1) = surf(ax3, A, B, fullLim{3}(2) * ones(2), flipud(rot90(rgb(max(img, [], 3)))));
        [A, C] = meshgrid(fullLim{1}, fullLim{3});
        w(2) = surf(ax3, A, fullLim{2}(2) * ones(2), C, permute(rgb(squeeze(max(img, [], 2))), [2, 1, 3]));
        [B, C] = meshgrid(fullLim{2}, fullLim{3});
        w(3) = surf(ax3, fullLim{1}(2) * ones(2), B, C, permute(rgb(squeeze(max(img, [], 1))), [2, 1, 3]));
        set(w, 'FaceColor', 'texturemap', 'EdgeColor', 'none', 'FaceAlpha', 0.8, 'PickableParts', 'none')
    end

    function refreshList()
        keep = stats.Length >= minLenBox.Value;
        if minConBox.Value > 0
            keep = keep & stats.Contrast >= minConBox.Value;
        end
        S = stats(keep, :);
        if strcmp(sortBox.Value, 'ID')
            S = sortrows(S, 'ID', 'ascend');
        else
            S = sortrows(S, sortBox.Value, 'descend');
        end
        shown = S.ID;
        data = S{:, :};
        data(:, 7) = round(data(:, 7));
        syncing = true;
        tbl.Data = data;
        syncing = false;
        updateVisibility()
        if isempty(shown)
            countLabel.Text = 'No vessels pass the filters';
        elseif any(shown == current)
            select(current)
        else
            select(shown(1))
        end
    end

    function select(k)
        current = k;
        row = find(shown == k, 1);
        syncing = true;
        if isempty(row)
            tbl.Selection = [];
        else
            tbl.Selection = row;
            scroll(tbl, 'row', row)
        end
        syncing = false;
        countLabel.Text = sprintf('Vessel ID %d  (%d of %d listed, %d total)', k, max([row, 0]), numel(shown), nv);

        P = paths{k};
        a = arcs{k};

        % Tube along the centerline, colored by distance along it
        radius = stats.Radius(k);
        if ~isfinite(radius) || strcmp(unit, 'voxel')
            radius = radiusUnit;
        end
        [X, Y, Z] = tubeMesh(P, max(0.6 * radius, 0.4 * radiusUnit), 14);
        set(tube, 'XData', X, 'YData', Y, 'ZData', Z, 'CData', repmat(a, 1, size(X, 2)))
        tubeArcMm = a;
        ax3.CLim = [0, max(a(end), eps)];
        set(startDot, 'XData', P(1, 1), 'YData', P(1, 2), 'ZData', P(1, 3))

        if isfield(vessels, 'lumenIdx')
            [i1, i2, i3] = ind2sub(n, vessels(k).lumenIdx);
        else
            [i1, i2, i3] = ind2sub(n, vessels(k).PixelIdxList);
        end
        set(lumenDots, 'XData', coords{1}(i1), 'YData', coords{2}(i2), 'ZData', coords{3}(i3))

        title(ax3, sprintf('Vessel %d:  length %.2f %s,  depth %.2f %s', k, a(end), unit, stats.Depth(k), unit))
        updateVisibility()
        setLimits()

        % Projections through the slab that contains the vessel (+/- 2 voxels)
        vox = vessels(k).coordsDim123;
        for j = 1:3
            pd = planes(j, 3);
            range = max(min(vox(:, pd)) - 2, 1) : min(max(vox(:, pd)) + 2, n(pd));
            index = {':', ':', ':'};
            index{pd} = range;
            M = squeeze(max(img(index{:}), [], pd)); % [horizontal, vertical]
            slabIm(j).CData = M.';
            slabAx(j).CLim = [0, max(double(prctile(M(:), 99.5)), eps)];
            set(slabLine(j), 'XData', P(:, planes(j, 1)), 'YData', P(:, planes(j, 2)))
            title(slabAx(j), sprintf('MIP, %s %.1f to %.1f', axisNames{pd}, ...
                min(coords{pd}(range)), max(coords{pd}(range))))
        end

        % Intensity along the centerline
        v = zeros(size(P));
        for j = 1:3
            v(:, j) = interp1(coords{j}, 1:n(j), P(:, j), 'linear', 'extrap');
        end
        set(profLine, 'XData', a, 'YData', interpVol(v(:, 1), v(:, 2), v(:, 3)))
        xlim(profAx, [0, max(a(end), eps)])
        drawnow limitrate
    end

    function updateVisibility()
        for j = 1:nv
            others(j).Visible = allBox.Value && j ~= current && any(shown == j);
        end
        set(wall, 'Visible', mipBox.Value)
        lumenDots.Visible = lumenBox.Value;
    end

    function setLimits()
        if zoomBox.Value
            P = paths{current};
            mid = (max(P, [], 1) + min(P, [], 1)) / 2;
            half = max(max(P, [], 1) - min(P, [], 1)) / 2 + 5 * radiusUnit;
            lim = {mid(1) + [-half, half], mid(2) + [-half, half], mid(3) + [-half, half]};
            ax3.Clipping = 'on';
        else
            lim = fullLim;
        end
        if ~isequal([ax3.XLim; ax3.YLim; ax3.ZLim], vertcat(lim{:}))
            ax3.CameraViewAngleMode = 'auto'; % drop any scroll-wheel zoom
            xlim(ax3, lim{1}); ylim(ax3, lim{2}); zlim(ax3, lim{3})
        end
    end

    function tf = isOnView(obj)
        tf = ~isempty(obj) && isequal(ancestor(obj, 'axes'), ax3);
    end

    % Keep the projections on the three faces farthest from the camera, so
    % they never cover the vessels
    function placeWalls()
        look = ax3.CameraTarget - ax3.CameraPosition;
        face = zeros(1, 3);
        for j = 1:3
            face(j) = fullLim{j}(1 + (look(j) > 0));
        end
        wall(3).XData = face(1) * ones(2);
        wall(2).YData = face(2) * ones(2);
        wall(1).ZData = face(3) * ones(2);
    end

    function onMouseDown(~, event)
        if ~isOnView(event.HitObject), return, end
        if strcmp(fig.SelectionType, 'open') % double-click
            view(ax3, defaultView)
            ax3.CameraViewAngleMode = 'auto';
            placeWalls()
            dragStart = [];
            return
        end
        dragStart = fig.CurrentPoint;
        dragView = ax3.View;
        dragged = false;
    end

    function onMouseMove(~, event)
        overView = isOnView(event.HitObject);
        if isempty(dragStart), return, end
        move = fig.CurrentPoint - dragStart;
        dragged = dragged || norm(move) > 3;
        if ~dragged, return, end
        ax3.CameraViewAngleMode = 'manual'; % keeps the size constant while turning
        view(ax3, dragView(1) - 0.5 * move(1), min(max(dragView(2) - 0.5 * move(2), -90), 90))
        placeWalls()
        drawnow limitrate
    end

    function onMouseUp(~, ~)
        if isempty(dragStart), return, end
        wasClick = ~dragged && norm(fig.CurrentPoint - dragStart) <= 3;
        if ~wasClick
            onMouseMove([], struct('HitObject', ax3)) % apply the final position
        end
        dragStart = [];
        if wasClick
            pickVessel()
        end
    end

    % Select the listed vessel closest to the line of sight under the pointer
    function pickVessel()
        ray = ax3.CurrentPoint; % front and back points of that line [2 x 3]
        u = ray(2, :) - ray(1, :);
        u = u / max(norm(u), eps);
        best = 0.02 * diff(ax3.XLim); % how close the click has to be
        hit = 0;
        for j = 1:nv
            if ~others(j).Visible, continue, end
            rel = paths{j} - ray(1, :);
            dist = min(vecnorm(rel - (rel * u.') * u, 2, 2));
            if dist < best
                best = dist;
                hit = j;
            end
        end
        if hit > 0
            select(hit)
        end
    end

    function onScroll(~, event)
        if ~overView, return, end
        camzoom(ax3, 1.1 ^ -event.VerticalScrollCount)
    end

    function step(direction)
        if isempty(shown), return, end
        row = find(shown == current, 1);
        if isempty(row), row = 1; end
        row = mod(row - 1 + direction, numel(shown)) + 1;
        select(shown(row))
    end

    function onTableSelect(~, event)
        if syncing || isempty(event.Selection), return, end
        select(shown(event.Selection(1)))
    end

    function onKey(~, event)
        switch event.Key
            case 'rightarrow', step(1)
            case 'leftarrow', step(-1)
        end
    end
end

% Surface of a tube of constant radius around the path P [m, 3], using a
% rotation-minimizing frame so the surface does not twist. Rows follow the path
function [X, Y, Z] = tubeMesh(P, radius, nSides)
    m = size(P, 1);
    T = zeros(m, 3);
    for j = 1:3
        T(:, j) = gradient(P(:, j));
    end
    T = T ./ max(vecnorm(T, 2, 2), eps);
    [~, smallest] = min(abs(T(1, :)));
    ref = zeros(1, 3); ref(smallest) = 1;
    u = cross(T(1, :), ref); u = u / norm(u);
    theta = linspace(0, 2*pi, nSides + 1);
    X = zeros(m, nSides + 1); Y = X; Z = X;
    for i = 1:m
        u = u - dot(u, T(i, :)) * T(i, :);
        u = u / max(norm(u), eps);
        w = cross(T(i, :), u);
        ring = P(i, :) + radius * (cos(theta).' * u + sin(theta).' * w);
        X(i, :) = ring(:, 1); Y(i, :) = ring(:, 2); Z(i, :) = ring(:, 3);
    end
end
