function [ok, cmp] = test_c_receiver(prfMode, receiverBin, port, targetIdx, replayOnly, cfarMethod, cfarType, trackMethod, radarMode, overrides)
%TEST_C_RECEIVER  The C receiver (radar_receiver_<os>/, <os> = windows or linux: receiver_dir.m) against the MATLAB processing.
%
%   [ok, cmp] = TEST_C_RECEIVER(prfMode, receiverBin, port) runs the
%   six-target scenario of test_six_targets ('fixed', 'staggered' or 'scan2scan'
%   PRF; 'scan2scan' simulates two scans, so the PRF changes once) and
%   streams the DDC output of every PRI over UDP (int16, 1400-byte payloads)
%   to the C receiver, which processes it live and records the datagrams.
%   Every plot of the MATLAB processing must have a C plot in the same
%   beam/range/Doppler cell (+-1) with nearly the same range, azimuth,
%   elevation, radial velocity and SNR, and the C receiver must have no
%   extra plots. The recording is then replayed through the receiver: the
%   plots must be identical to the live ones, and the processing time per
%   PRI is reported.
%
%   receiverBin: the radar_receiver program (default
%   radar_receiver_<os>/build/radar_receiver, see radar_receiver_<os>/README.md).
%   port: UDP port (default 50000 fixed, 50001 staggered).
%   targetIdx: simulate only the sectors of these targets (default: all six).
%   replayOnly = true: skip the simulation and the live run, and only replay
%   the recording of an earlier run against its saved MATLAB plots (to check
%   a changed receiver quickly).
%   cfarMethod: '2d' (default), 'range' or 'doppler' (cfg.cfar.method).
%   cfarType: 'ca' (default), 'go', 'so' or 'os' (cfg.cfar.type).
%   trackMethod: 'ekf' (default) or 'pmbm' (cfg.track.method).
%   radarMode: radar mode (default 3, dual LFM; e.g. 2: the short pulse sent at
%   11 us and receive windows set in the PRI, modes/radar_config_mode_2.m); its
%   settings, then prfMode, cfarMethod, cfarType and trackMethod.
%   overrides: further settings {path, value; ...} applied last, e.g.
%   {'prf.staggerSet', 3; 'wave.short.codeIndex', 2; 'rx.manualDdc', true;
%    'rx.nDdc', 1820; 'rx.ddcT0_s', 0} (the output folder gets the suffix _custom).
%   The tracks of both programs are compared as well: the same track
%   numbers, update by update, with positions within 20 m.
%   Needs a POSIX shell (Linux, macOS) to start the receiver in the background.

if nargin < 1, prfMode = 'fixed'; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));
if nargin < 2 || isempty(receiverBin)
    receiverBin = fullfile(receiver_dir(), 'build', 'radar_receiver');
end
if nargin < 3 || isempty(port), port = 50000 + strcmp(prfMode, 'staggered'); end
if nargin < 4, targetIdx = []; end
if nargin < 5, replayOnly = false; end
if nargin < 6 || isempty(cfarMethod), cfarMethod = '2d'; end
if nargin < 7 || isempty(cfarType), cfarType = 'ca'; end
if nargin < 8 || isempty(trackMethod), trackMethod = 'ekf'; end
if nargin < 9 || isempty(radarMode), radarMode = 3; end
if nargin < 10, overrides = cell(0, 2); end
if ~exist(receiverBin, 'file')
    error('C receiver %s not found: build it first (radar_receiver_<os>/README.md)', receiverBin);
end

%% Configuration: the six-target scenario, DDC output streamed over UDP
cfg = lfm_mode_config();
if radarMode ~= 3
    cfg.modes.available = unique([cfg.modes.available(:).', radarMode]);
    cfg.modes.active = radarMode;
    cfg = apply_radar_mode(cfg);
end
cfg.prf.mode        = prfMode;
cfg.cfar.method     = cfarMethod;
cfg.cfar.type       = cfarType;
cfg.track.method    = trackMethod;
cfg.clutter.enable  = true;
if isempty(cfg.wave.long.rxEnd_s), cfg.rx.maxRange_m = 50e3; end   % (a set window keeps its end)
for j = 1:size(overrides, 1)
    parts = strsplit(overrides{j, 1}, '.');
    cfg = setfield(cfg, parts{:}, overrides{j, 2});
end
cfg.targets         = six_targets_scenario();
if strcmp(prfMode, 'scan2scan'), cfg.sim.nScans = 2; end   % the second scan has the second PRF
modeTag = '';  if radarMode ~= 3, modeTag = sprintf('_mode%d', radarMode); end
if ~isempty(overrides), modeTag = [modeTag '_custom']; end
cfg.io.outFolder    = fullfile(root, 'output', ['c_receiver_' prfMode '_' cfarType '_' cfarMethod '_' trackMethod modeTag]);
cfg.io.saveRaw      = false;
cfg.display.enable  = false;
cfg.udp.enable      = true;
cfg.udp.port        = port;
if isempty(targetIdx), targetIdx = 1:numel(cfg.targets); end
cfg.sim.sectors_deg = target_sectors(setup_radar(cfg), cfg.targets(targetIdx));
out = cfg.io.outFolder;
if ~exist(out, 'dir'), mkdir(out); end

cfgFile  = fullfile(out, 'radar_config.bin');
refFile  = fullfile(out, 'matlab_plots.mat');
recFile  = fullfile(out, 'ddc_stream.rec');
plotsC   = fullfile(out, 'plots_c_live.csv');
plotsR   = fullfile(out, 'plots_c_replay.csv');
tracksC  = fullfile(out, 'tracks_c_live.csv');
liveLog  = fullfile(out, 'receiver_live.log');
replayLog = fullfile(out, 'receiver_replay.log');
doneFile = fullfile(out, 'receiver_live.done');
if replayOnly
    if ~exist(recFile, 'file') || ~exist(refFile, 'file')
        error('No recording of an earlier run in %s', out);
    end
    ref = load(refFile);
    export_receiver_config(cfg, cfgFile);           % the current format for the current receiver
    if exist(plotsR, 'file'), delete(plotsR); end
    ok = true;
    liveDone = false;
else
    for f = {recFile, refFile, plotsC, plotsR, tracksC, liveLog, replayLog, doneFile}
        if exist(f{1}, 'file'), delete(f{1}); end
    end
    export_receiver_config(cfg, cfgFile);

    %% Live: start the receiver, run the simulation, wait for the receiver
    cmd = sprintf(['("%s" --config "%s" --port %d --record "%s" --plots-csv "%s" --tracks-csv "%s" ' ...
                   '--idle-timeout 20 --quiet > "%s" 2>&1; echo $? > "%s") &'], receiverBin, cfgFile, port, recFile, ...
                  plotsC, tracksC, liveLog, doneFile);
    status = system(cmd);
    if status ~= 0, error('Could not launch radar_receiver on UDP port %d (status %d). See %s.', port, status, liveLog); end
    pause(2);                                       % the receiver opens its socket
    results = run_radar_sim(cfg);
    liveText = wait_for_receiver(doneFile, liveLog, 120);
    fprintf('\n--- C receiver (live) ---\n%s', liveText);
    ref.nExpected = sum(pulse_schedule(results.sys).active);
    if results.nProcessed ~= ref.nExpected
        error('MATLAB processed %d of %d scheduled PRIs.', results.nProcessed, ref.nExpected);
    end
    check_receiver_pris(0, liveText, ref.nExpected);
    ref.plots = results.plots;                      % MATLAB plots and the axes needed to compare
    ref.axes = compare_axes(results.sys);
    ref.trackLog = results.tracker.log;
    save(refFile, '-struct', 'ref');

    %% Compare the plots and the tracks
    cmp = compare_plots(ref.plots, read_plots_csv(plotsC), ref.axes);
    ok = cmp.ok;
    if results.sys.track.enable
        cmp.tracksOk = compare_tracks(ref.trackLog, tracksC);
        ok = ok && cmp.tracksOk;
    end
    liveDone = true;
end

%% Replay of the recording: same plots, processing time
status = system(sprintf('"%s" --config "%s" --replay "%s" --plots-csv "%s" --quiet > "%s" 2>&1', ...
                        receiverBin, cfgFile, recFile, plotsR, replayLog));
logText = fileread(replayLog);
fprintf('\n--- C receiver (replay) ---\n%s', logText);
if ~isfield(ref, 'nExpected')                         % reference saved by an earlier release
    ref.nExpected = sum(pulse_schedule(setup_radar(cfg)).active);
end
check_receiver_pris(status, logText, ref.nExpected);
if liveDone
    same = exist(plotsR, 'file') && strcmp(fileread(plotsR), fileread(plotsC));
    fprintf('Replay plots identical to the live plots: %s\n', ternary(same, 'yes', 'NO'));
    ok = ok && same;
else
    cmp = compare_plots(ref.plots, read_plots_csv(plotsR), ref.axes);
    ok = cmp.ok;
end
tok = regexp(logText, 'Processing time per PRI: ([\d.]+) ms', 'tokens', 'once');
if ~isempty(tok), cmp.msPerPri = str2double(tok{1}); end
fprintf('Result (%s PRF, CFAR %s %s, %s tracker, C receiver vs MATLAB): %s\n', prfMode, upper(cfarType), cfarMethod, ...
        upper(trackMethod), ternary(ok, 'PASS', 'FAIL'));
end

function ax = compare_axes(sys)
% Cell sizes used by compare_plots (of the sub-pulses that are on: a mode may have one only).
ax.rangeCell_m = 0;  lambda = 0;
for p = {'short', 'long'}
    wv = sys.wave.(p{1});
    if wv.enable && numel(wv.range_m) >= 2
        ax.rangeCell_m = max(ax.rangeCell_m, diff(wv.range_m(1:2)));
        lambda = max(lambda, wv.lambda_m);
    end
end
ax.velocityBin_mps = lambda / 2 * abs(sys.dop.f_Hz(2) - sys.dop.f_Hz(1));
ax.nfft = sys.dop.nfft;
end

function cmp = compare_plots(pm, pc, ax)
% Matches every MATLAB plot with a C plot (same sub-pulse, beam/range/Doppler
% cell +-1 (Doppler circular), azimuth within 0.5 deg) and checks the values.
tol.range_m = 1.01 * ax.rangeCell_m;
tol.az_deg = 0.2;  tol.el_deg = 0.2;  tol.snr_dB = 0.5;
tol.vr_mps = 1.01 * ax.velocityBin_mps;
nfft = ax.nfft;
usedC = false(1, numel(pc));
cmp.ok = true;
cmp.maxDiff = struct('range_m', 0, 'az_deg', 0, 'el_deg', 0, 'vr_mps', 0, 'snr_dB', 0, 'hits', 0);
fprintf('\n%5s %6s | %9s %9s | %7s %7s | %6s %6s | %7s %7s | %5s %5s | %4s %4s | %s\n', 'pulse', 't[s]', ...
    'R MATLAB', 'R C', 'az M', 'az C', 'el M', 'el C', 'vr M', 'vr C', 'SNR M', 'SNR C', 'hitM', 'hitC', 'result');
for i = 1:numel(pm)
    m = pm(i);
    best = 0;
    for j = find(~usedC)
        c = pc(j);
        dD = abs(c.dIdx + 1 - m.dIdx);  dD = min(dD, nfft - dD);
        if strcmp(c.pulse, m.pulse) && abs(c.beam + 1 - m.beam) <= 1 && abs(c.rIdx + 1 - m.rIdx) <= 1 ...
                && dD <= 1 && abs(wrap180(c.az_deg - m.az_deg)) < 0.5
            if best == 0 || abs(c.time_s - m.time_s) < abs(pc(best).time_s - m.time_s)
                best = j;
            end
        end
    end
    if best == 0
        cmp.ok = false;
        fprintf('%5s %6.2f | %9.1f %9s | no C plot  <-- FAIL\n', m.pulse, m.time_s, m.range_m, '-');
        continue
    end
    usedC(best) = true;
    c = pc(best);
    d.range_m = abs(c.range_m - m.range_m);
    d.az_deg = abs(wrap180(c.az_deg - m.az_deg));
    d.el_deg = abs(c.el_deg - m.el_deg);
    if isnan(c.el_deg) && isnan(m.el_deg), d.el_deg = 0; end
    d.vr_mps = abs(c.vr_mps - m.vr_mps);
    d.snr_dB = abs(c.snr_dB - m.snr_dB);
    d.hits = abs(c.hits - m.hits);
    good = d.range_m <= tol.range_m && d.az_deg <= tol.az_deg && d.el_deg <= tol.el_deg ...
        && d.vr_mps <= tol.vr_mps && d.snr_dB <= tol.snr_dB;
    cmp.ok = cmp.ok && good;
    for f = fieldnames(d).'
        cmp.maxDiff.(f{1}) = max(cmp.maxDiff.(f{1}), d.(f{1}));
    end
    fprintf('%5s %6.2f | %9.1f %9.1f | %7.2f %7.2f | %6.2f %6.2f | %7.2f %7.2f | %5.1f %5.1f | %4d %4d | %s\n', ...
        m.pulse, m.time_s, m.range_m, c.range_m, m.az_deg, c.az_deg, m.el_deg, c.el_deg, m.vr_mps, c.vr_mps, ...
        m.snr_dB, c.snr_dB, m.hits, c.hits, ternary(good, 'ok', '<-- FAIL'));
end
for j = find(~usedC)
    c = pc(j);
    cmp.ok = false;
    fprintf('extra C plot: %s t %.2f s, az %.2f deg, R %.1f m, vr %.2f m/s, SNR %.1f dB  <-- FAIL\n', ...
        c.pulse, c.time_s, c.az_deg, c.range_m, c.vr_mps, c.snr_dB);
end
cmp.nMatlab = numel(pm);
cmp.nC = numel(pc);
fprintf('Plots: MATLAB %d, C %d; largest differences: range %.1f m, az %.3f deg, el %.3f deg, vr %.3f m/s, SNR %.2f dB, hits %d\n', ...
    cmp.nMatlab, cmp.nC, cmp.maxDiff.range_m, cmp.maxDiff.az_deg, cmp.maxDiff.el_deg, cmp.maxDiff.vr_mps, ...
    cmp.maxDiff.snr_dB, cmp.maxDiff.hits);
end

function ok = compare_tracks(logM, fileC)
% MATLAB track log (track_update.m: EKF or PMBM) against the track updates of the C receiver (--tracks-csv).
txt = strtrim(fileread(fileC));
lines = strsplit(txt, {'\n', '\r'});
C = zeros(0, 12);
for i = 2:numel(lines)
    if isempty(strtrim(lines{i})), continue; end
    v = str2double(strsplit(lines{i}, ','));
    C(end+1, :) = v(1:12); %#ok<AGROW>                  % (then the acceleration)
end
C = C(C(:, 3) == 0, :);                                % updates only (not the deletions)
n = min(size(C, 1), size(logM, 1));
sameId = all(C(1:n, 1) == logM(1:n, 2)) && all(C(1:n, 2) == logM(1:n, 3)) && all(C(1:n, 11) == logM(1:n, 10));
dPos = 0;
if n > 0, dPos = max(sqrt(sum((C(1:n, 5:7) - logM(1:n, 4:6)).^2, 2))); end
ok = size(C, 1) == size(logM, 1) && sameId && dPos < 20;
fprintf('Track updates: MATLAB %d, C %d (%d confirmed tracks); same tracks: %s, largest position difference %.2f m: %s\n', ...
    size(logM, 1), size(C, 1), numel(unique(logM(logM(:, 3) == 1, 2))), ternary(sameId, 'yes', 'NO'), dPos, ...
    ternary(ok, 'ok', 'FAIL'));
end

function p = read_plots_csv(fileName)
% Plot list written by the C receiver (--plots-csv), 0-based cell indices.
p = struct('time_s', {}, 'az_deg', {}, 'range_m', {}, 'el_deg', {}, 'vr_mps', {}, 'snr_dB', {}, ...
           'pulse', {}, 'hits', {}, 'beam', {}, 'rIdx', {}, 'dIdx', {}, 'pulseNumber', {});
if ~exist(fileName, 'file'), return; end
lines = strsplit(strtrim(fileread(fileName)), {'\n', '\r'});
for i = 2:numel(lines)                                   % line 1: column names
    if isempty(strtrim(lines{i})), continue; end
    f = strsplit(lines{i}, ',');
    v = str2double(f);
    p(end+1) = struct('time_s', v(1), 'az_deg', v(2), 'range_m', v(3), 'el_deg', v(4), 'vr_mps', v(5), ...
        'snr_dB', v(6), 'pulse', f{7}, 'hits', v(8), 'beam', v(9), 'rIdx', v(10), 'dIdx', v(11), ...
        'pulseNumber', v(12)); %#ok<AGROW>
end
end

function s = ternary(cond, a, b)
if cond, s = a; else, s = b; end
end
