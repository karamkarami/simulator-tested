function ok = test_ddc_replay()
%TEST_DDC_REPLAY  Record the DDC output to files and replay it over UDP with the PRI timing.
%
%   A short run (1 element, one target, no clutter, a 0.5 deg sector, about
%   14 PRIs) saves the DDC output of every PRI (cfg.io.saveDdc) and no raw
%   data (cfg.io.saveRaw = false). The files must hold the same I/Q as the
%   DDC output, replay_ddc_udp.m must send them to localhost bit-exact with
%   their header, and the PRIs must leave on time: median delay below 10 % of
%   the PRI (single late PRIs come from the operating system and are allowed)
%   and, with 'catchUp', the replay must last as long as the recording.
%   When the C sender radar_receiver_<os>/build/radar_stream_send is built, it
%   sends the same files, saved with -v6 and with -v7 (compressed), and they
%   must arrive bit-exact as well. A recorded RDDC stream also checks
%   omitted sectors, a counter wrap and the transition between loops.

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));

cfg = radar_config();
cfg.ant.nElements   = 1;
cfg.clutter.enable  = false;
cfg.display.enable  = false;
cfg.console.enable     = false;
cfg.sim.sectors_deg = [10 10.5];
cfg.targets         = make_target('A', 10, 20e3, 10.2, 1000, 0, 0);
cfg.io.outFolder    = fullfile(root, 'output', 'test_ddc_replay');
cfg.io.saveRaw      = false;
cfg.io.rawFolder    = fullfile(cfg.io.outFolder, 'raw_pulses');   % must not be created
cfg.io.saveDdc      = true;
cfg.io.ddcFolder    = fullfile(cfg.io.outFolder, 'ddc_pulses');
if exist(cfg.io.rawFolder, 'dir')
    rmdir(cfg.io.rawFolder, 's');
end
if exist(cfg.io.ddcFolder, 'dir')
    delete(fullfile(cfg.io.ddcFolder, 'ddc_*.mat'));
end
res = run_radar_sim(cfg);
files = dir(fullfile(cfg.io.ddcFolder, 'ddc_*.mat'));
filesOk = numel(files) == res.nProcessed && ~exist(cfg.io.rawFolder, 'dir');
d = load(fullfile(cfg.io.ddcFolder, files(1).name));
filesOk = filesOk && isa(d.I, 'int16') && isequal(size(d.I), [res.sys.nDdc, 1]) && isequal(size(d.Q), size(d.I));

port = 50124;
try
    rx = udp_receiver_open(port, 2);
catch err
    fprintf('DDC replay test: SKIPPED (no UDP support: %s)\n', err.message);
    ok = filesOk;
    return
end
% The operating system can stall the sender for milliseconds now and then:
% the timing is checked on the best of up to 3 replays, the data on every one.
dataOk = true;
timingOk = false;
pri = mean(res.sys.pri);
expected = (numel(files) - 1) * pri;
for attempt = 1:3
    stats = replay_ddc_udp(cfg.io.ddcFolder, 'host', '127.0.0.1', 'port', port, ...
                           'format', "rddc", 'catchUp', true, 'verbose', false);
    for k = 1:numel(files)
        [hdr, I, Q] = udp_receive_pulse(rx);
        d = load(fullfile(cfg.io.ddcFolder, files(k).name));
        dataOk = dataOk && isequal(I, d.I) && isequal(Q, d.Q) && hdr.pulseNumber == d.hdr.pulseNumber ...
                 && hdr.time_s == d.hdr.time_s && isequal(hdr.shortDdcIdx, d.hdr.shortDdcIdx);
    end
    timingOk = median(stats.late_s) < 0.1*pri && abs(stats.sent_s(end) - expected) < 1e-4 + stats.late_s(end);
    if timingOk, break; end
end

% The C sender (radar_receiver_<os>/build/radar_stream_send), when it is built:
% the same files as saved (-v6) and compressed (-v7) must arrive bit-exact
cOk = true;
cText = 'C sender not built';
sender = fullfile(receiver_dir(), 'build', 'radar_stream_send');
if ispc, sender = [sender '.exe']; end
if exist(sender, 'file')
    v7Folder = fullfile(cfg.io.outFolder, 'ddc_pulses_v7');
    if exist(v7Folder, 'dir')
        delete(fullfile(v7Folder, 'ddc_*.mat'));
    else
        mkdir(v7Folder);
    end
    for k = 1:numel(files)
        d = load(fullfile(cfg.io.ddcFolder, files(k).name));
        save_ddc_file(v7Folder, '-v7', d.hdr, d.I, d.Q);
    end
    for folder = {cfg.io.ddcFolder, v7Folder}
        [status, out] = system(sprintf('"%s" "%s" --port %d --quiet', sender, folder{1}, port));
        cOk = cOk && status == 0;
        for k = 1:numel(files)
            try
                [hdr, I, Q] = udp_receive_pulse(rx);
            catch
                cOk = false;
                break
            end
            d = load(fullfile(cfg.io.ddcFolder, files(k).name));
            cOk = cOk && isequal(I, d.I) && isequal(Q, d.Q) && hdr.pulseNumber == d.hdr.pulseNumber ...
                  && hdr.time_s == d.hdr.time_s && abs(hdr.antennaAz_deg - d.hdr.antennaAz_deg) < 1e-4 ...
                  && isequal(hdr.shortDdcIdx, d.hdr.shortDdcIdx) && isequal(hdr.longDdcIdx, d.hdr.longDdcIdx);
        end
        if status ~= 0, fprintf('%s', out); end
    end
    cOk = recorded_sectors(sender, port, rx, cfg.io.outFolder, d, pri) && cOk;
    cText = sprintf('C sender (-v6, -v7 and recorded stream) %s', ternary(cOk, 'ok', 'FAIL'));
end
clear rx
ok = filesOk && dataOk && timingOk && cOk;
fprintf(['DDC recording and replay (%d PRIs in %.3f ms for %.3f ms of PRIs, delay median %.1f us, max %.1f us, ', ...
         'replay %d): files %s, data %s, timing %s, %s: %s\n'], numel(files), 1e3*stats.sent_s(end), 1e3*expected, ...
        1e6*median(stats.late_s), 1e6*stats.maxLate_s, attempt, ternary(filesOk, 'ok', 'FAIL'), ternary(dataOk, 'ok', 'FAIL'), ...
        ternary(timingOk, 'ok', 'FAIL'), cText, ternary(ok, 'PASS', 'FAIL'));
end

function ok = recorded_sectors(sender, port, rx, folder, d, pri)
% RDDC carries timestamps but no PRI duration. The first gap crosses
% the uint32 wrap, the last one determines the spacing into loop two.
rec = fullfile(folder, 'sectors.rec');
steps = [0 5 6 9];
pulses = mod(2^32 - 3 + steps, 2^32);
fid = fopen(rec, 'wb', 'ieee-le');
if fid < 0, error('Could not write %s', rec); end
closeFile = onCleanup(@() fclose(fid));
for k = 1:numel(steps)
    hdr = d.hdr;
    hdr.pulseNumber = pulses(k);
    hdr.time_s = steps(k)*pri;
    packets = udp_make_packets(hdr, d.I, d.Q, 1400);
    for j = 1:numel(packets)
        fwrite(fid, numel(packets{j}), 'uint32');
        fwrite(fid, packets{j}, 'uint8');
    end
end
clear closeFile
ok = true;
offsets = [steps, steps + steps(end) + 1];
expected = mod(pulses(1) + offsets, 2^32);
for compact = [false true]
    opt = ternary(compact, '--no-gaps', '');
    csv = fullfile(folder, sprintf('sectors_%d.csv', compact));
    if exist(csv, 'file'), delete(csv); end
    [status, msg] = system(sprintf('"%s" "%s" --port %d --loops 2 --catch-up %s --timing-csv "%s" --quiet', ...
                                   sender, rec, port, opt, csv));
    if status ~= 0, error('Recorded RDDC replay failed: %s', msg); end
    timing = dlmread(csv, ',', 1, 0);
    % Compare scheduled intervals, independent of OS wake-up delays.
    intervals = diff(offsets)*pri;
    if compact, intervals(:) = pri; end
    good = isequal(timing(:, 1).', expected) && all(abs(diff(timing(:, 2)).' - intervals) < 2e-8);
    for k = 1:numel(expected)
        [hdr, I, Q] = udp_receive_pulse(rx);
        good = good && hdr.pulseNumber == expected(k) && abs(hdr.time_s - offsets(k)*pri) < 1e-10 ...
               && isequal(I, d.I) && isequal(Q, d.Q);
    end
    fprintf('  Recorded RDDC sectors (%s), wrap and two loops: %s\n', ...
            ternary(compact, '--no-gaps', 'keep gaps'), ternary(good, 'PASS', 'FAIL'));
    ok = ok && good;
end
end

function s = ternary(cond, a, b)
if cond, s = a; else, s = b; end
end
