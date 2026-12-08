function voxelSpectrogramGUI(S, dispVol, varargin)
% VOXELSPECTROGRAMGUI  Pick a voxel from orthogonal slice views to plot its spectrogram.
%
%   Spectrogram counterpart to voxelTimeseriesGUI. S is a
%   [nz x nx x ny x nWin x nFreq] array of per-window spectra (e.g. the
%   sliding-window FFT built in LFO3D.m), i.e. squeeze(S(z,x,y,:,:)) is
%   the [nWin x nFreq] spectrogram at voxel (z,x,y). S may be complex
%   (raw FFT output) or real (already a magnitude/power).
%
%   voxelSpectrogramGUI(S) opens a figure with three orthogonal slice
%   views through the current voxel (Z-X at fixed Y, Z-Y at fixed X,
%   X-Y at fixed Z), the voxel's spectrogram (time vs frequency), and
%   its window-averaged spectrum. Click (and drag) on any of the three
%   slice views to move the voxel -- the other views update. The
%   displayed volume defaults to the mean spectral magnitude of S.
%
%   voxelSpectrogramGUI(S, dispVol) displays dispVol, a separate
%   [nz x nx x ny] volume (e.g. the power Doppler map), instead of the
%   default (must match S's spatial size). Pass [] to use the default
%   while still supplying other options below.
%
%   voxelSpectrogramGUI(...,'Time',t) sets the time axis of the
%   spectrogram, one value per window (default 1:nWin), e.g. the start
%   or center time of each window [s].
%
%   voxelSpectrogramGUI(...,'Freq',f) sets the frequency axis, one value
%   per spectral bin (default 1:nFreq), e.g. the fftshifted axis [Hz] or a
%   CWT axis. The values need not be evenly spaced or ascending, but must
%   be distinct. Each bin is drawn at its own frequency, with cell edges
%   halfway to its neighbors. Windows are likewise drawn at their own
%   'Time' values.
%
%   voxelSpectrogramGUI(...,'FreqScale',scale) sets the frequency axis
%   scale: 'auto' (default), 'linear' or 'log'. 'auto' uses 'log' for
%   logarithmically spaced positive frequencies (e.g. a CWT) and 'linear'
%   otherwise. On a log scale the cell edges are geometric midpoints.
%
%   voxelSpectrogramGUI(...,'Mode',mode) sets the initial quantity
%   plotted: 'abs' (default), 'power', 'db' or 'angle'. Can be changed
%   from the Display menu in the figure.
%
%   voxelSpectrogramGUI(...,'FreqRange',[fmin fmax]) limits the
%   displayed frequency range (default: the full axis).
%
%   voxelSpectrogramGUI(...,'Timecourse',X) adds a panel below the
%   spectrogram showing the selected voxel's timecourse, squeeze(X(z,x,y,:)).
%   X is a real [nz x nx x ny x nT] array, typically the signal S was
%   computed from. The panel's time axis is aligned (and zoom-linked) with
%   the spectrogram's.
%
%   voxelSpectrogramGUI(...,'TimecourseTime',tx) sets the time of each
%   sample of X, in the same units as 'Time'. Defaults to 'Time' when
%   nT == nWin; required when 'Time' is given and nT differs from nWin
%   (e.g. a sliding-window FFT).
%
%   Controls in the figure: Display (quantity shown), Hide DC (blank the
%   zero-frequency bin, which usually dominates PDI spectra; disabled if
%   no bin is at zero), f >= 0 only (show positive frequencies only;
%   disabled on a log scale), Lock CLim (freeze the spectrogram color
%   limits while moving between voxels, to compare voxels on the same
%   scale).
%
%   Additional Name/Value pairs: 'CLim', 'Colormap' (slice views),
%   'SpecCLim', 'SpecColormap' (spectrogram).

if nargin<2
    dispVol = [];
end

p = inputParser;
addParameter(p,'Time',[]);
addParameter(p,'Freq',[]);
addParameter(p,'Mode','abs');
addParameter(p,'FreqRange',[]);
addParameter(p,'FreqScale','auto');
addParameter(p,'CLim',[]);
addParameter(p,'Colormap','gray');
addParameter(p,'SpecCLim',[]);
addParameter(p,'SpecColormap','turbo');
addParameter(p,'Timecourse',[]);
addParameter(p,'TimecourseTime',[]);
parse(p,varargin{:});

if ndims(S)~=5 && ndims(S)~=4
    error('voxelSpectrogramGUI:badSize',...
        'S must be [nz x nx x ny x nWin x nFreq]; got %s.',mat2str(size(S)));
end
[nz,nx,ny,nw,nf] = size(S);

t = p.Results.Time;
if isempty(t)
    t = 1:nw;
    tLabel = 'Window';
else
    tLabel = 'Time [s]';
end
t = t(:).';
if numel(t)~=nw
    error('voxelSpectrogramGUI:sizeMismatch',...
        '''Time'' has %d elements but S has %d windows.',numel(t),nw);
end

f = p.Results.Freq;
if isempty(f)
    f = 1:nf;
    fLabel = 'Frequency bin';
else
    fLabel = 'Frequency [Hz]';
end
f = double(f(:).');
if numel(f)~=nf
    error('voxelSpectrogramGUI:sizeMismatch',...
        '''Freq'' has %d elements but S has %d frequency bins.',numel(f),nf);
end
if ~all(isfinite(f)) || numel(unique(f))~=nf
    error('voxelSpectrogramGUI:badFreq','''Freq'' values must be finite and distinct.');
end
[f,fOrder] = sort(f); % ascending, for drawing; fOrder maps back into S

freqScale = validatestring(p.Results.FreqScale,{'auto','linear','log'});
if strcmp(freqScale,'auto')
    if isLogSpaced(f), freqScale = 'log'; else, freqScale = 'linear'; end
end
isLog = strcmp(freqScale,'log');
if isLog && f(1)<=0
    error('voxelSpectrogramGUI:badFreqScale','A log frequency scale needs all ''Freq'' > 0.');
end

tc = p.Results.Timecourse;
hasTC = ~isempty(tc);
tTC = [];
if hasTC
    if ~isreal(tc) || ndims(tc)>4 || ~isequal([size(tc,1),size(tc,2),size(tc,3)],[nz,nx,ny])
        error('voxelSpectrogramGUI:badTimecourse',...
            '''Timecourse'' must be a real [%d x %d x %d x nT] array.',nz,nx,ny);
    end
    nT = size(tc,4);
    tTC = p.Results.TimecourseTime;
    if isempty(tTC)
        if nT==nw
            tTC = t;
        elseif isempty(p.Results.Time)
            tTC = 1:nT;
        else
            error('voxelSpectrogramGUI:sizeMismatch',...
                ['''Timecourse'' has %d samples but S has %d windows; ',...
                'supply ''TimecourseTime''.'],nT,nw);
        end
    end
    tTC = tTC(:).';
    if numel(tTC)~=nT
        error('voxelSpectrogramGUI:sizeMismatch',...
            '''TimecourseTime'' has %d elements but ''Timecourse'' has %d samples.',numel(tTC),nT);
    end
end

if isempty(dispVol)
    % mean spectral magnitude, accumulated one window at a time so a large
    % complex S is never duplicated
    dispVol = zeros(nz,nx,ny);
    for wi = 1:nw
        dispVol = dispVol + mean(abs(double(S(:,:,:,wi,:))),5);
    end
    dispVol = dispVol/nw;
end
if ~isequal(size(dispVol),[nz,nx,ny])
    error('voxelSpectrogramGUI:sizeMismatch',...
        'dispVol is [%d x %d x %d] but must match S''s spatial size [%d x %d x %d].',...
        size(dispVol,1),size(dispVol,2),size(dispVol,3),nz,nx,ny);
end

modes = {'abs','power','db','angle'};
modeNames = {'|S|','Power |S|^2','dB','Phase'};
modeIdx = find(strcmpi(p.Results.Mode,modes),1);
if isempty(modeIdx)
    error('voxelSpectrogramGUI:badMode','''Mode'' must be one of: %s.',strjoin(modes,', '));
end

dcIdx = find(abs(f) <= 1e-6*max(abs(f)),1); % zero-frequency bin, if there is one

% drawing order and cell edges. Sorted only now, so that a timecourse which
% defaulted to 'Time' above keeps its original sample order
[tSorted,tOrder] = sort(double(t));
tEdges = binEdges(tSorted,false);
fEdges = binEdges(f,isLog);

% initial voxel = volume center
z0 = max(1,round(nz/2));
x0 = max(1,round(nx/2));
y0 = max(1,round(ny/2));

fig = figure('Name','Voxel Spectrogram Viewer','NumberTitle','off');

% View 1: Z-X slice at fixed Y
ax1 = subplot(2,3,1,'Parent',fig);
im1 = imagesc(ax1, squeeze(dispVol(:,:,y0)));
axis(ax1,'image'); colormap(ax1,p.Results.Colormap); colorbar(ax1);
if ~isempty(p.Results.CLim), set(ax1,'CLim',p.Results.CLim); end
hold(ax1,'on');
mk1 = plot(ax1, NaN, NaN, 'r+', 'MarkerSize',12,'LineWidth',2);
xlabel(ax1,'X (col)'); ylabel(ax1,'Z (row)');

% View 2: Z-Y slice at fixed X
ax2 = subplot(2,3,2,'Parent',fig);
im2 = imagesc(ax2, squeeze(dispVol(:,x0,:)));
axis(ax2,'image'); colormap(ax2,p.Results.Colormap); colorbar(ax2);
if ~isempty(p.Results.CLim), set(ax2,'CLim',p.Results.CLim); end
hold(ax2,'on');
mk2 = plot(ax2, NaN, NaN, 'r+', 'MarkerSize',12,'LineWidth',2);
xlabel(ax2,'Y (col)'); ylabel(ax2,'Z (row)');

% View 3: X-Y slice at fixed Z
ax3 = subplot(2,3,3,'Parent',fig);
im3 = imagesc(ax3, squeeze(dispVol(z0,:,:)));
axis(ax3,'image'); colormap(ax3,p.Results.Colormap); colorbar(ax3);
if ~isempty(p.Results.CLim), set(ax3,'CLim',p.Results.CLim); end
hold(ax3,'on');
mk3 = plot(ax3, NaN, NaN, 'r+', 'MarkerSize',12,'LineWidth',2);
xlabel(ax3,'Y (col)'); ylabel(ax3,'X (row)');

% Spectrogram (time on x, frequency on y)
if hasTC
    % taller figure, with the lower panels raised to fit the timecourse
    set(fig,'Units','normalized','OuterPosition',[0.1 0.08 0.7 0.85]);
    specPos = [0.07 0.32 0.46 0.19];
    spPos = [0.69 0.32 0.27 0.19];
else
    specPos = [0.07 0.17 0.50 0.27];
    spPos = [0.69 0.17 0.27 0.27];
end
specAx = axes('Parent',fig,'Position',specPos);
% pcolor, unlike imagesc, places every cell between its own edges. Flat
% shading colors a cell by its lower-left vertex, so the last row and column
% of the (padded) color data are never shown
specSurf = pcolor(specAx, tEdges, fEdges, NaN(nf+1,nw+1));
set(specSurf,'EdgeColor','none');
set(specAx,'Color',[0.85 0.85 0.85],'Layer','top','Box','off','TickDir','out',...
    'YScale',freqScale,'XLim',tEdges([1 end]));
colormap(specAx,p.Results.SpecColormap);
specCB = colorbar(specAx);
xlabel(specAx,tLabel);
ylabel(specAx,fLabel);

% Window-averaged spectrum
spAx = axes('Parent',fig,'Position',spPos);
hold(spAx,'on');
spLine = plot(spAx, f, NaN(size(f)), 'k');
xlabel(spAx,fLabel);
grid(spAx,'on');
set(spAx,'XScale',freqScale);
if isLog
    % 1-2-5 ticks: the default log ticks label only whole decades
    ticks = reshape([1;2;5]*10.^(floor(log10(fEdges(1))):ceil(log10(fEdges(end)))),1,[]);
    ticks = ticks(ticks>=fEdges(1) & ticks<=fEdges(end));
    if numel(ticks)>=3
        set(specAx,'YTick',ticks);
        set(spAx,'XTick',ticks);
    end
end

% Voxel timecourse, sharing the spectrogram's time axis
tcAx = gobjects(0);
tcLine = gobjects(0);
if hasTC
    % pin the colorbar and axes so both time axes keep the same width
    specCB.Position = [specPos(1)+specPos(3)+0.01, specPos(2), 0.012, specPos(4)];
    specAx.Position = specPos;
    xlabel(specAx,'');
    tcAx = axes('Parent',fig,'Position',[specPos(1) 0.12 specPos(3) 0.15]);
    tcLine = plot(tcAx, tTC, NaN(size(tTC)), 'k');
    xlabel(tcAx,tLabel);
    ylabel(tcAx,'Signal');
    grid(tcAx,'on');
    tLim = [min([tEdges(1), tTC]), max([tEdges(end), tTC])];
    set([specAx, tcAx],'XLim',tLim);
    linkaxes([specAx, tcAx],'x');
end

% Controls
ui.ModeLbl = uicontrol(fig,'Style','text','Units','normalized',...
    'Position',[0.02 0.02 0.07 0.04],'String','Display:','HorizontalAlignment','right');
ui.Mode = uicontrol(fig,'Style','popupmenu','Units','normalized',...
    'Position',[0.095 0.025 0.12 0.04],'String',modeNames,'Value',modeIdx);
ui.HideDC = uicontrol(fig,'Style','checkbox','Units','normalized',...
    'Position',[0.25 0.02 0.12 0.04],'String','Hide DC','Value',1);
ui.PosOnly = uicontrol(fig,'Style','checkbox','Units','normalized',...
    'Position',[0.38 0.02 0.14 0.04],'String','f >= 0 only','Value',0);
ui.Lock = uicontrol(fig,'Style','checkbox','Units','normalized',...
    'Position',[0.53 0.02 0.14 0.04],'String','Lock CLim','Value',0);

if isempty(dcIdx)
    set(ui.HideDC,'Value',0,'Enable','off');
end
if isLog
    set(ui.PosOnly,'Enable','off');
end

if ~isempty(p.Results.SpecCLim)
    set(specAx,'CLim',p.Results.SpecCLim);
    set(ui.Lock,'Value',1);
end

vars = struct('S',{S},'Time',t,'Freq',f,'DCIdx',dcIdx,'FreqRange',p.Results.FreqRange,...
    'TOrder',tOrder,'FOrder',fOrder,'FreqEdges',fEdges,'IsLog',isLog,...
    'Modes',{modes},'ModeNames',{modeNames},...
    'DispVol',dispVol,'VolSize',[nz,nx,ny],'nWin',nw,'nFreq',nf,...
    'Ax1',ax1,'Ax2',ax2,'Ax3',ax3,'Im1',im1,'Im2',im2,'Im3',im3,...
    'Mk1',mk1,'Mk2',mk2,'Mk3',mk3,...
    'SpecAxes',specAx,'SpecSurf',specSurf,'SpecCB',specCB,...
    'SpAxes',spAx,'SpLine',spLine,'UI',ui,...
    'TC',{tc},'TCAxes',tcAx,'TCLine',tcLine,...
    'Fig',fig,'Voxel',[z0,x0,y0]);

set(im1,'ButtonDownFcn',{@sliceClick,1});
set(im2,'ButtonDownFcn',{@sliceClick,2});
set(im3,'ButtonDownFcn',{@sliceClick,3});
set(fig,'WindowButtonUpFcn',@(~,~) set(fig,'WindowButtonMotionFcn',''));

set(ui.Mode,'Callback',@(~,~) modeChanged(fig));
set([ui.HideDC, ui.PosOnly, ui.Lock],'Callback',@(~,~) updateVoxel(fig));

guidata(fig, vars);
updateVoxel(fig);

end

% Callback subfunctions to support UI actions
function sliceClick(src,~,viewID)
    fig = ancestor(src,'figure');
    vars = guidata(fig);
    vars = pickVoxelFromView(vars, viewID);
    guidata(fig, vars);
    updateVoxel(fig);
    set(fig,'WindowButtonMotionFcn',{@dragMotion,viewID});
end

function dragMotion(fig,~,viewID)
    vars = guidata(fig);
    vars = pickVoxelFromView(vars, viewID);
    guidata(fig, vars);
    updateVoxel(fig);
end

function modeChanged(fig)
    % A color scale locked for one quantity is meaningless for another
    vars = guidata(fig);
    set(vars.UI.Lock,'Value',0);
    updateVoxel(fig);
end

function vars = pickVoxelFromView(vars, viewID)
    % Reads the clicked point on the given slice axes and updates the
    % two voxel coordinates that axes' image spans (row = y-axis of
    % the image, col = x-axis).
    nz = vars.VolSize(1); nx = vars.VolSize(2); ny = vars.VolSize(3);
    voxel = vars.Voxel;

    switch viewID
        case 1
            ax = vars.Ax1;
        case 2
            ax = vars.Ax2;
        case 3
            ax = vars.Ax3;
    end
    pt = get(ax,'CurrentPoint');
    c = round(pt(1,1));
    r = round(pt(1,2));

    switch viewID
        case 1 % Z-X slice: col=X, row=Z
            if c>=1 && c<=nx && r>=1 && r<=nz
                voxel(2) = c; voxel(1) = r;
            end
        case 2 % Z-Y slice: col=Y, row=Z
            if c>=1 && c<=ny && r>=1 && r<=nz
                voxel(3) = c; voxel(1) = r;
            end
        case 3 % X-Y slice: col=Y, row=X
            if c>=1 && c<=ny && r>=1 && r<=nx
                voxel(3) = c; voxel(2) = r;
            end
    end
    vars.Voxel = voxel;
end

function updateVoxel(fig)
    vars = guidata(fig);
    z0 = vars.Voxel(1); x0 = vars.Voxel(2); y0 = vars.Voxel(3);
    nw = vars.nWin; nf = vars.nFreq;
    ui = vars.UI;

    set(vars.Im1,'CData', squeeze(vars.DispVol(:,:,y0)));
    set(vars.Im2,'CData', squeeze(vars.DispVol(:,x0,:)));
    set(vars.Im3,'CData', squeeze(vars.DispVol(z0,:,:)));

    set(vars.Mk1,'XData',x0,'YData',z0);
    set(vars.Mk2,'XData',y0,'YData',z0);
    set(vars.Mk3,'XData',y0,'YData',x0);

    title(vars.Ax1, sprintf('Z-X slice (Y=%d)',y0));
    title(vars.Ax2, sprintf('Z-Y slice (X=%d)',x0));
    title(vars.Ax3, sprintf('X-Y slice (Z=%d)',z0));

    % [nWin x nFreq] spectrogram of the selected voxel
    sv = double(reshape(vars.S(z0,x0,y0,:,:), nw, nf));
    sv = sv(vars.TOrder, vars.FOrder); % ascending time and frequency

    mode = vars.Modes{get(ui.Mode,'Value')};
    switch mode
        case 'abs'
            Z = abs(sv);
            sp = mean(Z,1);
            cbLabel = '|S|';
            spLabel = 'Mean |S|';
        case 'power'
            Z = abs(sv).^2;
            sp = mean(Z,1);
            cbLabel = '|S|^2';
            spLabel = 'Mean |S|^2';
        case 'db'
            Z = 20*log10(abs(sv) + eps);
            sp = 10*log10(mean(abs(sv).^2,1) + eps);
            cbLabel = '|S| [dB]';
            spLabel = 'Mean power [dB]';
        case 'angle'
            Z = angle(sv);
            sp = mean(abs(sv),1); % a mean phase is not meaningful; show magnitude
            cbLabel = 'Phase [rad]';
            spLabel = 'Mean |S|';
    end
    Z = Z.';  % [nFreq x nWin]: frequency on y, time on x

    if get(ui.HideDC,'Value')
        Z(vars.DCIdx,:) = NaN;
        sp(vars.DCIdx) = NaN;
    end

    % NaN (hidden DC) cells are not drawn, leaving the gray axes color.
    % Z is padded by one row and column to match the cell edges
    set(vars.SpecSurf,'CData',Z([1:end end],[1:end end]));
    set(vars.SpLine,'YData',sp);

    if get(ui.Lock,'Value')
        set(vars.SpecAxes,'CLimMode','manual');
    else
        set(vars.SpecAxes,'CLimMode','auto');
    end
    vars.SpecCB.Label.String = cbLabel;
    ylabel(vars.SpAxes,spLabel);

    % frequency limits (shared by the spectrogram y-axis and spectrum x-axis)
    if ~isempty(vars.FreqRange)
        flim = vars.FreqRange;
    else
        flim = vars.FreqEdges([1 end]);
    end
    if vars.IsLog
        if flim(1)<=0, flim(1) = vars.FreqEdges(1); end
    elseif get(ui.PosOnly,'Value')
        flim(1) = max(flim(1),0);
    end
    if flim(2)>flim(1)
        set(vars.SpecAxes,'YLim',flim);
        set(vars.SpAxes,'XLim',flim);
    end
    ylim(vars.SpAxes,'auto');

    title(vars.SpecAxes, sprintf('Spectrogram at voxel (Z=%d, X=%d, Y=%d)',z0,x0,y0));
    title(vars.SpAxes, 'Window-averaged spectrum');

    % timecourse of the selected voxel (unaffected by the display options)
    if ~isempty(vars.TC)
        set(vars.TCLine,'YData',double(reshape(vars.TC(z0,x0,y0,:),1,[])));
    end
end

function tf = isLogSpaced(f)
    % True for ascending positive values with a constant ratio (but not a
    % constant difference)
    tf = false;
    if numel(f)<3 || f(1)<=0, return; end
    dl = diff(log(f));
    d = diff(f);
    tol = 1e-3;
    tf = max(dl)-min(dl) <= tol*mean(dl) && max(d)-min(d) > tol*mean(d);
end

function e = binEdges(v,isLog)
    % Edges of the cells centered on the ascending values v: halfway between
    % neighbors (geometric midpoints if isLog), mirrored at both ends
    if isLog, v = log(v); end
    if v(end)==v(1)
        e = [v(1)-0.5, v(2:end), v(end)+0.5];
    else
        mid = (v(1:end-1)+v(2:end))/2;
        e = [2*v(1)-mid(1), mid, 2*v(end)-mid(end)];
    end
    if isLog, e = exp(e); end
end
