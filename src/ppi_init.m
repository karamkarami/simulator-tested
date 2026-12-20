function ppi = ppi_init(sys)
%PPI_INIT  Create the interactive PPI (plan position indicator) display.
%   ppi = PPI_INIT(sys) creates the figure. ppi_update.m draws the antenna,
%   the true targets and the plots; ppi_callbacks.m handles the interaction:
%     mouse wheel          zoom in/out around the cursor
%     left drag            pan
%     double click         reset the view (whole instrumented range)
%     hover over a plot    data tip with range, azimuth, elevation, radial
%                          velocity, SNR, time, sub-pulse, hits, beam
%     click on a plot      pin its data tip (click again to remove it)
%     hover over a track   data tip with number, state, position, height (3-D),
%                          speed, heading, updates
%     keys                 + / - zoom, arrows pan, r reset, c clear the
%                          pinned data tips, space pause/resume the display,
%                          d next display mode
%   Range-Doppler tab (map of the selected beam and, below it, the Doppler
%   spectrum of a range bin or the range profile of a Doppler bin: 'Below map'
%   in the panel): wheel zoom at the cursor (Shift: horizontal axis only, Ctrl:
%   vertical only), drag pan, double click all of it again, hover data tip of
%   the cell / detection / point, click pin it (a click on the map also selects
%   the cell for the plot below it; again: remove; c or 'Remove data tips').
%   Pause display (button, space): no new data is drawn until Resume.
%   The panel on the right selects what is shown: the plots (after the plot
%   extractor), the CFAR detections before the extractor (each detection is
%   an arc over the azimuth step of its CPI update, so a target appears as an
%   arc about one beamwidth long), both, or the raw video (the DDC output of
%   the elements averaged non-coherently, the receive intervals of both
%   sub-pulses joined, colour = power above the noise; ppi_video_init.m),
%   the DBF output (only with the DBF), the pulse compression output or the
%   SLC output (only with the sidelobe canceller) of the beam chosen in
%   'Beam' (DBF out, MF out, SLC out; the same colours);
%   shows or hides the short/long-pulse
%   data, the true targets, range rings, plot labels and the antenna; filters
%   by SNR and age; shows or hides the tracks (hollow triangles: confirmed
%   magenta, tentative gray, with a velocity leader); shows the mean
%   time per PRI of every block, of the console output and of the display
%   [us]; sets the CFAR threshold [dB]
%   of the selected CFAR method of the running processing
%   (Apply; Default = the value from the method's Pfa); clears the display; and
%   saves a screenshot (PNG). The MATLAB zoom/pan/data tip tools of the axes
%   toolbar also work.
cfg  = sys.cfg;
rMax = cfg.display.maxRange_m;
if isempty(rMax), rMax = cfg.rx.maxRange_m; end
rMax = rMax / 1e3;                                         % km
if cfg.display.visible, vis = 'on'; else, vis = 'off'; end

fig = figure('Name', 'PPI', 'Color', 'k', 'Visible', vis, 'InvertHardcopy', 'off', ...
             'NumberTitle', 'off', 'Position', [100 60 1040 880]);
if cfg.display.visible                                     % maximized at the start
    try
        set(fig, 'WindowState', 'maximized');              % MATLAB R2018a and newer
    catch
        scr = get(0, 'ScreenSize');                        % Octave: the whole screen
        if all(scr(3:4) > 100), set(fig, 'Position', [1 1 scr(3) scr(4)]); end
    end
end
ax  = axes('Parent', fig, 'Color', 'k', 'XColor', [0.6 0.6 0.6], 'YColor', [0.6 0.6 0.6], ...
           'Units', 'normalized', 'Position', [0.07 0.12 0.66 0.8]);
hold(ax, 'on');
% Raw video ('Video' display mode), under everything else; colour scale in the upper right corner
h.video = image('Parent', ax, 'XData', rMax*[-1 1], 'YData', rMax*[-1 1], 'CData', zeros(2, 2, 3), ...
                'Visible', 'off', 'HitTest', 'off');
set(ax, 'YDir', 'normal');
axis(ax, 'equal');
axis(ax, rMax*[-1.05 1.05 -1.05 1.05]);
xlabel(ax, 'East [km]');
ylabel(ax, 'North [km]');
if exist('disableDefaultInteractivity', 'file')
    disableDefaultInteractivity(ax);                       % our own wheel zoom / drag pan
end

%% Range rings and azimuth spokes
ringStep = 10^floor(log10(rMax/2));
if rMax/ringStep > 6, ringStep = 2*ringStep; end
phi  = linspace(0, 2*pi, 361);
gray = [0.25 0.25 0.25];
h.rings = [];
for r = ringStep:ringStep:rMax
    h.rings(end+1) = plot(ax, r*sin(phi), r*cos(phi), '-', 'Color', gray, 'HitTest', 'off', 'Clipping', 'on');
    h.rings(end+1) = text(r*sind(45), r*cosd(45), sprintf('%g km', r), 'Color', [0.5 0.5 0.5], ...
                          'Parent', ax, 'HitTest', 'off', 'Clipping', 'on');
end
for a = 0:30:330
    h.rings(end+1) = plot(ax, [0 rMax*sind(a)], [0 rMax*cosd(a)], '-', 'Color', gray, 'HitTest', 'off', 'Clipping', 'on');
    h.rings(end+1) = text(1.03*rMax*sind(a), 1.03*rMax*cosd(a), sprintf('%d', a), 'Color', [0.5 0.5 0.5], ...
                          'Parent', ax, 'HorizontalAlignment', 'center', 'HitTest', 'off', 'Clipping', 'on');
end

%% Antenna, true targets, plots
h.ant    = plot(ax, [0 0], [0 rMax], '-', 'Color', [0 0.8 0], 'LineWidth', 1.5, 'HitTest', 'off', 'Clipping', 'on');
h.truth  = plot(ax, NaN, NaN, 's', 'Color', [1 0.3 0.3], 'MarkerSize', 10);
h.names  = gobjects_compat(numel(cfg.targets));
h.tracks = gobjects_compat(numel(cfg.targets));
for i = 1:numel(cfg.targets)
    h.names(i)  = text(NaN, NaN, ['  ' cfg.targets(i).name], 'Color', [1 0.3 0.3], 'Parent', ax, 'HitTest', 'off', 'Clipping', 'on');
    h.tracks(i) = plot(ax, NaN, NaN, ':', 'Color', [1 0.3 0.3], 'HitTest', 'off', 'Clipping', 'on');   % true track since t = 0
end
% CFAR detections before the plot extractor: one arc segment per detection
h.detShort = plot(ax, NaN, NaN, '-', 'Color', [0 0.55 0.65], 'LineWidth', 2.5, 'HitTest', 'off', 'Clipping', 'on');
h.detLong  = plot(ax, NaN, NaN, '-', 'Color', [0.75 0.55 0], 'LineWidth', 2.5, 'HitTest', 'off', 'Clipping', 'on');
h.short = plot(ax, NaN, NaN, 'o', 'Color', [0 0.9 1], 'MarkerFaceColor', [0 0.9 1], 'MarkerSize', 5);
h.long  = plot(ax, NaN, NaN, 'o', 'Color', [1 0.9 0], 'MarkerFaceColor', [1 0.9 0], 'MarkerSize', 5);
% Tracks: hollow triangles around the plot (confirmed: magenta, tentative: gray), velocity leaders
h.trackLead = plot(ax, NaN, NaN, '-', 'Color', [0.9 0.3 0.9], 'LineWidth', 1, 'HitTest', 'off', 'Clipping', 'on');
h.trackTent = plot(ax, NaN, NaN, '^', 'Color', [0.55 0.55 0.55], 'MarkerSize', 14, 'LineWidth', 1, ...
                   'HitTest', 'off', 'Clipping', 'on');
h.track = plot(ax, NaN, NaN, '^', 'Color', [1 0.35 1], 'MarkerSize', 14, 'LineWidth', 1.5, ...
               'HitTest', 'off', 'Clipping', 'on');
h.trackIds = [];                                           % track numbers next to confirmed tracks
h.labels = [];                                             % plot labels (option)
hLeg = legend([h.truth h.short h.long h.detShort h.detLong h.track], {'true target', 'plot (short)', ...
       'plot (long)', 'detection (short)', 'detection (long)', 'track'}, ...
       'TextColor', 'w', 'Color', 'k', 'Location', 'southoutside', 'Orientation', 'horizontal');
try
    set(hLeg, 'AutoUpdate', 'off');                        % data tips and labels stay out of the legend
catch
end
h.title = title(ax, '', 'Color', 'w');
video = ppi_video_init(sys, rMax*1e3);
h.videoBar = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.57 0.872 0.15 0.014], ...
                  'XColor', [0.7 0.7 0.7], 'YColor', 'k', 'Color', 'k', 'YTick', [], 'FontSize', 7, ...
                  'Visible', 'off', 'HitTest', 'off');
h.videoBarImg = image('Parent', h.videoBar, 'XData', [-3 video.span_dB], 'YData', [0 1], ...
                      'CData', reshape(video.cmap, 1, [], 3), 'Visible', 'off', 'HitTest', 'off');
set(h.videoBar, 'XLim', [-3 video.span_dB], 'YLim', [-0.5 1.5], 'XTick', 0:10:video.span_dB);
h.videoBarLabel = text(0.5, 2.4, 'video [dB above noise]', 'Parent', h.videoBar, 'Units', 'normalized', ...
                       'Color', [0.7 0.7 0.7], 'FontSize', 7, 'HorizontalAlignment', 'center', 'Visible', 'off');
% Second tab: range-Doppler map of the selected beam (colour = dB above the noise floor of the
% map), its colour scale, the Doppler spectrum of one range bin, and the PPI small next to them
h.rdAx = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.06 0.42 0.40 0.48], 'Color', 'k', ...
              'XColor', [0.6 0.6 0.6], 'YColor', [0.6 0.6 0.6], 'Visible', 'off', 'Layer', 'top');
hold(h.rdAx, 'on');
h.rdImg = image('Parent', h.rdAx, 'XData', [0 1], 'YData', [0 1], 'CData', zeros(2, 2, 3), 'Visible', 'off');
set(h.rdAx, 'YDir', 'normal');
h.rdNotch = plot(h.rdAx, NaN, NaN, '--', 'Color', [0.8 0.8 0.8], 'Visible', 'off', 'HitTest', 'off');
h.rdDet = plot(h.rdAx, NaN, NaN, 'o', 'Color', 'w', 'MarkerSize', 8, 'LineWidth', 1.2, 'Visible', 'off', 'HitTest', 'off');
h.rdCut = plot(h.rdAx, NaN, NaN, ':', 'Color', [1 1 1], 'Visible', 'off', 'HitTest', 'off');
xlabel(h.rdAx, 'Range [km]');  ylabel(h.rdAx, 'Radial velocity [m/s]');
h.rdTitle = title(h.rdAx, '', 'Color', 'w');
h.rdInfo = text(0, 1.015, '', 'Parent', h.rdAx, 'Units', 'normalized', 'Color', [0.7 0.7 0.7], ...
                'FontSize', 8, 'VerticalAlignment', 'bottom', 'Visible', 'off', 'HitTest', 'off');
h.rdBar = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.468 0.42 0.012 0.48], 'Color', 'k', ...
               'XColor', 'k', 'YColor', [0.6 0.6 0.6], 'XTick', [], 'YAxisLocation', 'right', 'FontSize', 7, ...
               'Visible', 'off', 'HitTest', 'off');
h.rdBarImg = image('Parent', h.rdBar, 'XData', [0 1], 'YData', [0 1], 'CData', reshape(video.cmap, [], 1, 3), ...
                   'Visible', 'off', 'HitTest', 'off');
set(h.rdBar, 'YDir', 'normal', 'XLim', [0 1]);
h.specAx = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.06 0.10 0.42 0.22], 'Color', 'k', ...
                'XColor', [0.6 0.6 0.6], 'YColor', [0.6 0.6 0.6], 'Visible', 'off', 'FontSize', 8);
hold(h.specAx, 'on');
h.specLine = plot(h.specAx, NaN, NaN, '-', 'Color', [0 0.9 1], 'LineWidth', 1.2, 'Visible', 'off');
h.specDet = plot(h.specAx, NaN, NaN, 'o', 'Color', 'w', 'Visible', 'off');
xlabel(h.specAx, 'Radial velocity [m/s]');  ylabel(h.specAx, 'Power [dB above noise]');
h.specTitle = title(h.specAx, '', 'Color', [0.8 0.8 0.8], 'FontSize', 8);
% data tips of the cell / point under the cursor (map, plot below it) and the pinned ones
tipStyle = {'Color', 'w', 'BackgroundColor', [0.05 0.2 0.05], 'EdgeColor', [0.3 0.9 0.3], 'FontSize', 8, ...
            'VerticalAlignment', 'top', 'Margin', 3, 'HitTest', 'off', 'Visible', 'off', 'Clipping', 'off'};
h.rdTip = text(0, 0, '', 'Parent', h.rdAx, tipStyle{:});
h.specTip = text(0, 0, '', 'Parent', h.specAx, tipStyle{:});
h.rdPinH = [];
set(fig, 'CurrentAxes', ax);                               % (axes(ax) would raise it above the scale)
% Tabs (Octave has no uitabgroup: two toggle buttons above the display)
h.tabBtn(1) = uicontrol(fig, 'Style', 'togglebutton', 'String', 'PPI', 'Units', 'normalized', ...
    'Position', [0.07 0.962 0.10 0.03], 'Value', 1, 'BackgroundColor', [0.25 0.25 0.25], 'ForegroundColor', 'w', ...
    'Callback', @(src, evt) ppi_callbacks('tab', fig, 1));
h.tabBtn(2) = uicontrol(fig, 'Style', 'togglebutton', 'String', 'Range-Doppler (selected beam)', ...
    'Units', 'normalized', 'Position', [0.175 0.962 0.20 0.03], 'Value', 0, 'BackgroundColor', [0.12 0.12 0.12], ...
    'ForegroundColor', [0.85 0.85 0.85], 'Callback', @(src, evt) ppi_callbacks('tab', fig, 2));
h.legend = hLeg;
h.axPos = get(ax, 'Position');                             % the PPI in the first tab

%% Data tip (hover) and selection marker
h.tip = text(0, 0, '', 'Parent', ax, 'Color', 'w', 'BackgroundColor', [0.12 0.12 0.12], ...
             'EdgeColor', [0.8 0.8 0.8], 'FontSize', 9, 'VerticalAlignment', 'bottom', ...
             'Visible', 'off', 'HitTest', 'off', 'Margin', 4);
h.sel = plot(ax, NaN, NaN, 'o', 'Color', 'w', 'MarkerSize', 13, 'LineWidth', 1.5, 'HitTest', 'off', 'Clipping', 'on');
h.pins = {};                                               % pinned data tips: {text, marker}

%% Control panel (right)
bg = [0.15 0.15 0.15];  fg = [0.9 0.9 0.9];
x0 = 0.76;  w = 0.22;  rowH = 0.03;
y = 0.95;
label = @(str, pos) uicontrol(fig, 'Style', 'text', 'String', str, 'Units', 'normalized', 'Position', pos, ...
                              'BackgroundColor', 'k', 'ForegroundColor', fg, 'HorizontalAlignment', 'left');
uicontrol(fig, 'Style', 'text', 'String', 'Display', 'Units', 'normalized', 'Position', [x0 y w rowH], ...
          'BackgroundColor', 'k', 'ForegroundColor', 'w', 'FontWeight', 'bold', 'HorizontalAlignment', 'left');
y = y - rowH;
label('Show', [x0 y 0.05 rowH]);
% the display modes: DBF out only with the DBF, SLC out only with the sidelobe canceller
[modes, modeNames] = ppi_display_modes(sys);
show0 = cfg.display.showMode;
if ~any(strcmp(show0, modes))
    warning('cfg.display.showMode = ''%s'' is not available (DBF / SLC switched off): the PPI shows the plots.', show0);
    show0 = 'plots';
end
h.ui.showMode = uicontrol(fig, 'Style', 'popupmenu', 'Units', 'normalized', 'Position', [x0+0.05 y w-0.05 rowH], ...
    'String', modeNames, ...
    'Value', find(strcmp(show0, modes)), ...
    'BackgroundColor', bg, 'ForegroundColor', fg, ...
    'Callback', @(src, evt) ppi_callbacks('option', fig, 'showMode', modes{get(src, 'Value')}));
opt.showMode = show0;
opt.modes = modes;
% Beam after the DBF: DBF out, MF out, SLC out and the range-Doppler map
y = y - rowH;
label('Beam', [x0 y 0.05 rowH]);
beamNames = cell(1, sys.nBeams);
for b = 1:sys.nBeams
    if sys.dbf.enabled
        beamNames{b} = sprintf('%d  (el %.1f deg)', b, sys.dbf.beamEl_deg(b));
    else
        beamNames{b} = sprintf('%d  (no DBF)', b);
    end
end
beam0 = 1;
if isfield(cfg.display, 'beam') && ~isempty(cfg.display.beam), beam0 = min(max(1, round(cfg.display.beam)), sys.nBeams); end
h.ui.beam = uicontrol(fig, 'Style', 'popupmenu', 'Units', 'normalized', 'Position', [x0+0.05 y w-0.05 rowH], ...
    'String', beamNames, 'Value', beam0, 'BackgroundColor', bg, 'ForegroundColor', fg, ...
    'Callback', @(src, evt) ppi_callbacks('option', fig, 'beam', get(src, 'Value')));
opt.beam = beam0;
opt.tab = 1;
% What the range-Doppler tab shows below the map: the Doppler spectrum of a range bin or the
% range profile of a Doppler bin
y = y - rowH;
label('Below map', [x0 y 0.05 rowH]);
lowerModes = {'spectrum', 'range'};
lower0 = 1;
if isfield(cfg.display, 'rdLowerPlot') && strcmpi(cfg.display.rdLowerPlot, 'range'), lower0 = 2; end
h.ui.rdLower = uicontrol(fig, 'Style', 'popupmenu', 'Units', 'normalized', 'Position', [x0+0.05 y w-0.05 rowH], ...
    'String', {'Doppler spectrum (range bin)', 'Range profile (Doppler bin)'}, 'Value', lower0, ...
    'BackgroundColor', bg, 'ForegroundColor', fg, ...
    'Callback', @(src, evt) ppi_callbacks('option', fig, 'rdLower', lowerModes{get(src, 'Value')}));
opt.rdLower = lowerModes{lower0};
checks = {'showShort', 'Short pulse', true;  'showLong', 'Long pulse', true;
          'showTruth', 'True targets', logical(cfg.display.showTruth);  'showRings', 'Range rings', true;
          'showLabels', 'Plot labels', false;  'showAntenna', 'Antenna', true;
          'showTracks', 'Tracks', logical(cfg.display.showTracks)};
for i = 1:size(checks, 1)                                  % two checkboxes per row
    if mod(i, 2), y = y - rowH; end
    xc = x0 + (1 - mod(i, 2)) * w/2;
    h.ui.(checks{i, 1}) = uicontrol(fig, 'Style', 'checkbox', 'String', checks{i, 2}, 'Value', checks{i, 3}, ...
        'Units', 'normalized', 'Position', [xc y w/2 rowH], 'BackgroundColor', bg, 'ForegroundColor', fg, ...
        'Callback', @(src, evt) ppi_callbacks('option', fig, checks{i, 1}, logical(get(src, 'Value'))));
    opt.(checks{i, 1}) = checks{i, 3};
end
y = y - 1.3*rowH;
label('Min. SNR [dB]', [x0 y 0.12 rowH]);
h.ui.minSnr = uicontrol(fig, 'Style', 'edit', 'String', '0', 'Units', 'normalized', ...
    'Position', [x0+0.13 y 0.09 rowH], 'BackgroundColor', bg, 'ForegroundColor', fg, ...
    'Callback', @(src, evt) ppi_callbacks('option', fig, 'minSnr_dB', str2double(get(src, 'String'))));
opt.minSnr_dB = 0;
y = y - rowH;
label('Shown', [x0 y 0.12 rowH]);
h.ui.history = uicontrol(fig, 'Style', 'popupmenu', 'String', {'all', 'last scan', 'last 2 scans'}, ...
    'Value', 1, 'Units', 'normalized', 'Position', [x0+0.13 y 0.09 rowH], 'BackgroundColor', bg, ...
    'ForegroundColor', fg, 'Callback', @(src, evt) ppi_callbacks('option', fig, 'history', get(src, 'Value') - 1));
opt.history = 0;                                           % 0 all, 1 last scan, 2 last two scans

% CFAR threshold of the running processing
cfar_dB = 10*log10(sys.cfar.alpha);
y = y - 1.4*rowH;
label('CFAR thr. [dB]', [x0 y 0.12 rowH]);
h.ui.cfar = uicontrol(fig, 'Style', 'edit', 'String', sprintf('%.2f', cfar_dB), 'Units', 'normalized', ...
    'Position', [x0+0.13 y 0.09 rowH], 'BackgroundColor', bg, 'ForegroundColor', fg);
y = y - 1.1*rowH;
h.ui.cfarApply = uicontrol(fig, 'Style', 'pushbutton', 'String', 'Apply', 'Units', 'normalized', ...
    'Position', [x0 y 0.105 rowH], 'BackgroundColor', bg, 'ForegroundColor', fg, ...
    'Callback', @(src, evt) ppi_callbacks('cfar', fig, str2double(get(h.ui.cfar, 'String'))));
h.ui.cfarDefault = uicontrol(fig, 'Style', 'pushbutton', 'String', 'Default', 'Units', 'normalized', ...
    'Position', [x0+0.115 y 0.105 rowH], 'BackgroundColor', bg, 'ForegroundColor', fg, ...
    'Callback', @(src, evt) ppi_callbacks('cfar', fig, cfar_dB));
y = y - rowH;
h.ui.cfarInfo = label('', [x0 y w rowH]);                 % set by ppi_callbacks('cfarApplied')
set(h.ui.cfarInfo, 'ForegroundColor', [0.7 0.9 0.7]);

buttons = {'Reset view', 'reset';  'Clear display', 'clear';  'Remove data tips', 'cleartips';
           'Pause display', 'pause';  'Save screenshot (PNG) ...', 'save'};
y = y - 0.3*rowH;
for i = 1:size(buttons, 1)
    y = y - 1.15*rowH;
    h.ui.(buttons{i, 2}) = uicontrol(fig, 'Style', 'pushbutton', 'String', buttons{i, 1}, 'Units', 'normalized', ...
        'Position', [x0 y w rowH], 'BackgroundColor', bg, 'ForegroundColor', fg, ...
        'Callback', @(src, evt) ppi_callbacks(buttons{i, 2}, fig));
end
y = y - 2.1*rowH;
h.cursor = uicontrol(fig, 'Style', 'text', 'String', '', 'Units', 'normalized', 'Position', [x0 y w 2*rowH], ...
                     'BackgroundColor', 'k', 'ForegroundColor', [0.7 0.9 0.7], 'HorizontalAlignment', 'left');
% Mean processing time of every block (set by ppi_callbacks('redraw') from ppi_update),
% bottom right above the help
helpH = 0.085;
mono = 'FixedWidth';                                       % MATLAB's monospaced font
if exist('OCTAVE_VERSION', 'builtin'), mono = 'Monospace'; end
h.timing = uicontrol(fig, 'Style', 'text', 'String', '', 'Units', 'normalized', ...
    'Position', [x0 0.015+helpH w 0.22], 'BackgroundColor', [0.08 0.08 0.08], ...
    'ForegroundColor', [0.85 0.85 0.85], 'HorizontalAlignment', 'left', 'FontName', mono, 'FontSize', 8);
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [x0 0.01 w helpH], ...
    'BackgroundColor', 'k', 'ForegroundColor', [0.6 0.6 0.6], 'HorizontalAlignment', 'left', ...
    'String', {'Wheel: zoom   Drag: pan', 'Double click: reset', 'Hover: tip   Click: pin', ...
               'Keys: + - arrows r c d space'});

%% State (used by ppi_update and ppi_callbacks)
opt.clearTime_s = -Inf;                                    % plots up to this time are cleared
opt.paused = false;
opt.cfarDefault_dB = cfar_dB;
opt.cfarRequest_dB = [];                                   % threshold to apply (ppi_update hands it over)
S.h = h;
S.ax = ax;
S.rMax = rMax;
S.home = rMax*[-1.05 1.05 -1.05 1.05];
S.opt = opt;
S.sys = sys;
S.data = struct('az_deg', 0, 't_s', 0, 'scan', 1, 'plots', [], 'dets', zeros(0, 10), ...
                'tracks', [], 'timing_us', [], 'timingPris', [], 'video', video, 'rd', []);
S.rdCursorBin = [];                                        % range-Doppler cell under the cursor (map):
S.rdCursorD = [];                                          % range bin and Doppler bin
S.rdSel = [];                                              % the selected cell [bin d] (click on the map)
S.rdPins = zeros(0, 2);                                    % pinned data tips of the tab: cells [bin d]
S.rdView = [];                                             % zoomed view of the map [x0 x1 v0 v1] ([] = all)
S.lowView = [];                                            % zoomed view of the plot below it ([] = all)
S.lowPts = zeros(0, 3);                                    % its points [x dB bin]
S.pending = [];                                            % data that came while the display was paused
S.vis = struct('x', [], 'y', [], 'idx', []);               % visible plots (for picking)
S.visDet = struct('x', [], 'y', [], 'idx', []);            % visible detections
S.visTrk = struct('x', [], 'y', [], 'idx', []);            % visible tracks
S.detArc_deg = sys.ant.rate_dps * mean(sys.pri) * cfg.proc.updateEvery;   % azimuth step of a CPI update
S.drag = [];
setappdata(fig, 'ppi', S);

set(fig, 'WindowScrollWheelFcn',  @(src, evt) ppi_callbacks('scroll', fig, evt), ...
         'WindowButtonDownFcn',   @(src, evt) ppi_callbacks('down', fig), ...
         'WindowButtonMotionFcn', @(src, evt) ppi_callbacks('move', fig), ...
         'WindowButtonUpFcn',     @(src, evt) ppi_callbacks('up', fig), ...
         'KeyPressFcn',           @(src, evt) ppi_callbacks('key', fig, evt));
ppi_callbacks('cfarApplied', fig, cfar_dB);
if isfield(cfg.display, 'tab') && strcmpi(cfg.display.tab, 'rd')
    ppi_callbacks('tab', fig, 2);
end

ppi.fig = fig;
ppi.ax = ax;
ppi.rMax = rMax;
ppi.video = video;                                         % filled by ppi_video_add.m (run_radar_sim.m)
end

function g = gobjects_compat(n)
% Empty graphics handle array (gobjects in MATLAB, doubles in Octave).
if exist('gobjects', 'builtin') || exist('gobjects', 'file')
    g = gobjects(1, n);
else
    g = zeros(1, n);
end
end
