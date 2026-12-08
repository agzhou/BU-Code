function plotScalogramPhase(t, f, phase)
% PLOTSCALOGRAMPHASE  Phase of one scalogram vs time and (log) frequency.
%
%   plotScalogramPhase(t, f, phase) draws the [nT x nf] array phase [rad]
%   into the current axes. t is the time of each sample [s] and f the
%   frequency of each column [Hz], e.g. the CWT axis: positive, and not
%   necessarily evenly spaced or ascending. Unlike imagesc, which spaces
%   rows evenly between f(1) and f(end), each cell is drawn at its own
%   frequency on a log axis.

t = double(t(:).');
[f, order] = sort(double(f(:).'));
C = phase(:, order).';  % [nf x nT], ascending frequency

% pcolor takes cell edges; it never shows the last row and column of C, so pad
tEdges = midEdges(t);
fEdges = exp(midEdges(log(f))); % geometric midpoints
h = pcolor(tEdges, fEdges, C([1:end end], [1:end end]));
set(h, 'EdgeColor', 'none')

ticks = reshape([1;2;5]*10.^(floor(log10(fEdges(1))):ceil(log10(fEdges(end)))), 1, []);
set(gca, 'YScale', 'log', 'YTick', ticks, 'Layer', 'top', 'TickDir', 'out', 'Box', 'off')
xlabel('Time [s]')
ylabel('Frequency [Hz]')
cb = colorbar;
cb.Label.String = 'Phase [rad]';
end

function e = midEdges(v)
% Edges halfway between neighboring values, mirrored at both ends
mid = (v(1:end-1) + v(2:end))/2;
e = [2*v(1) - mid(1), mid, 2*v(end) - mid(end)];
end
