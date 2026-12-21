function ok = test_vbdr()
%TEST_VBDR  TVR frame bytes, two UDP subchannels, replay and setup checks.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));
port = 50129;
try
    rx = udp_receiver_open(port, 2);
catch err
    fprintf('  TVR loopback: SKIPPED (no UDP support: %s)\n', err.message);
    rx = [];
end
records = cell(1, 2);
ns = 15240;   % 12240 spectrum and 3000 noise samples in the IF packet
for mode = 0:1
    cfg = radar_config();
    cfg.modes.active = mode;
    cfg = apply_radar_mode(cfg);
    cfg.udp.format = 'vbdr';
    cfg.clutter.enable = false;
    cfg.console.enable = false;
    cfg.wave.long.fc_Hz = 178e6;
    if mode == 0
        cfg.wave.short.fc_Hz = 178e6;
        cfg.wave.short.codeIndex = 4;
        cfg.wave.long.codeIndex = 4;
        n = 1939; code = 3; lens = [7836 30560];
    else
        n = 2240; code = 0; lens = [9040 30560];
    end
    sys = setup_radar(cfg);
    v = sys.vbdr;
    assert(v.mode == mode && v.nDdc == n && v.nSpectrum == ns && v.nPackets == 2);
    assert(v.port == 7121 && v.codeIndex == code && v.rfIndex == 28 && isequal(sys.chDbf, 1));
    assert(isempty(sys.chSlc) && ~sys.dbf.enabled);

    % The metadata words count complex samples on subchannel 0 and real
    % samples on subchannel 1. Check explicit byte values, including signs.
    I = int16([(1:n)' zeros(n, 1)]);  Q = -I;
    I(1:2, 1) = [-32768; 258];  Q(1:2, 1) = [32767; -2];
    hdr = pulse_header(sys, pulse_schedule(sys), 1);
    pri_us = [1185 1285];
    assert(abs(hdr.pri_s*1e6 - pri_us(mode+1)) < 1e-8);
    assert(abs(hdr.prevPri_s - hdr.pri_s) < 1e-12);
    hdr.pulseNumber = hex2dec('0A0B0C0D');
    hdr.antennaAz_deg = -90;
    hdr.prevPri_s = 1200e-6;
    hdr.spectrum = int16((-1:-1:-ns)');
    p = udp_make_packets(hdr, I, Q, [], v);
    assert(isequal(cellfun(@numel, p), lens));
    for j = 1:2
        packet = p{j};
        assert(isequal(packet(1:12), uint8([13 12 11 10 0 0 0 0 1 0 j-1 0])));
        counts = [n ns];
        assert(double(packet(13)) + 256*double(packet(14)) == counts(j));
        assert(double(packet(15)) + 256*double(packet(16)) == lens(j));
        assert(isequal(packet(17:36), uint8([13 12 0 192 0 0 85 85 176 4 0 0 0 0 0 0 code 0 28 0])));
        assert(all(packet(37:80) == 0));
    end
    assert(isequal(p{1}(81:88), uint8([0 128 255 127 2 1 254 255])));
    assert(isequal(p{2}(81:84), uint8([255 255 254 255])));
    prior = rmfield(hdr, 'spectrum');
    prior.prfNumber = 258;
    z = udp_make_vbdr(prior, I, Q, v);
    assert(isequal(z{1}(17:18), uint8([2 1])) && all(z{2}(81:end) == 0)); % board IQ recording
    prior.prfNumber = 65536;
    must_fail(@() udp_make_vbdr(prior, I, Q, v), 'PRF number');
    must_fail(@() udp_make_vbdr(hdr, I(2:end,:), Q(2:end,:), v), 'I/Q samples');
    if mode == 1
        must_fail(@() udp_make_vbdr(hdr, I(1:2221,:), Q(1:2221,:), v), '2240 I/Q samples');
    end
    bad = hdr; bad.spectrum = bad.spectrum(2:end);
    must_fail(@() udp_make_vbdr(bad, I, Q, v), 'real IF samples');
    bad.spectrum = hdr.spectrum(1:12240);     % missing noise gate
    must_fail(@() udp_make_vbdr(bad, I, Q, v), '15240 real IF samples');
    bad = hdr; bad.ddcT0_s = 0;
    must_fail(@() udp_make_vbdr(bad, I, Q, v), '2 MHz');
    if mode == 0, check_counters(hdr, I, Q, v); end

    if ~isempty(rx)
        cfg.udp.vbdr.port = port;
        tx = udp_sender_open(cfg.udp, v);
        tx = udp_send_pulse(tx, hdr, I, Q);
        [h, a, b, c] = udp_receive_pulse(rx, 'vbdr');
        assert(tx.loss == 0 && isequal(a, I(:,1)) && isequal(b, Q(:,1)) && isequal(c, hdr.spectrum));
        assert(h.mode == mode && h.frameNumber == hdr.pulseNumber && h.prfNumber == hex2dec('0C0D'));
        assert(h.codeIndex == code && h.rfIndex == 28 && h.antennaAz_deg == 270 && abs(h.prevPri_s - 0.0012) < 1e-12);

        % Packet loss at frame rollover, late and duplicate packets, wrong
        % marker, length, subchannel and inconsistent system parameters.
        hdr.pulseNumber = 2^32 - 1;
        old = udp_make_vbdr(hdr, -I, Q, v);
        hdr.pulseNumber = 2^32;
        p = udp_make_vbdr(hdr, I, Q, v);
        % IF size is the same in both modes. Resolve an IF-first frame by its IQ packet.
        udp_send_packets(tx, {old{1}, p{2}, old{2}, p{2}, p{1}});
        [h, a, b, c] = udp_receive_pulse(rx, 'vbdr');
        assert(h.mode == mode && h.frameNumber == 0 && isequal(a, I(:,1)) && isequal(b, Q(:,1)) && isequal(c, hdr.spectrum));
        % Exercise malformed datagrams in a separate burst to bound the UDP receive queue.
        udp_send_packets(tx, {p{2}, p{1}(1:end-2)});
        if mode == 1
            obsolete = p{1}(1:8964);
            obsolete(13:16) = uint8([173 8 4 35]);  % 2221 IQ pairs, 8964 bytes, little endian
            udp_send_datagram(tx, obsolete);
        end
        offsets = [9 11 13 15; 19 23 33 35];
        for batch = 1:2
            if batch > 1, udp_send_datagram(tx, p{2}); end
            for offset = offsets(batch,:)
                corrupt = p{1};
                corrupt(offset) = 255;
                corrupt(81) = 1;
                udp_send_datagram(tx, corrupt);
            end
            udp_send_datagram(tx, p{1});
            [h, a, b, c] = udp_receive_pulse(rx, 'vbdr');
            assert(h.frameNumber == 0 && isequal(a, I(:,1)) && isequal(b, Q(:,1)) && isequal(c, hdr.spectrum));
        end
        udp_sender_close(tx);
    end
    records{mode+1} = check_recording(cfg, rx, port, ns, lens, code);
    fprintf('  TVR mode %d: %d I/Q + %d IF samples, wire bytes, recording and replay passed\n', mode, n, ns);
end

if ~isempty(rx)
    check_mixed_replay(rx, port, records);
    check_rddc_replay(rx, port);
    check_loop_timing(rx, port, records);
end

% Explicit multi-element configurations still belong to RDDC.
cfg = radar_config(); cfg.udp.format = 'vbdr'; cfg.clutter.enable = false;
c = cfg; c.rx.nChannelsUsedDbf = [1 2];
must_fail(@() setup_radar(c), 'one IQ channel');
c = cfg; c.rx.nChannelsUsedDbf = 1; c.rx.nChannelsUsedSlc = 2;
must_fail(@() setup_radar(c), 'one IQ channel');
c = cfg; c.wave.long.fc_Hz = 170.5e6;
must_fail(@() setup_radar(c), 'whole MHz');
c.udp.format = 'rddc'; s = setup_radar(c);
assert(isnan(s.vbdr.f2) && s.dbf.enabled);
c = cfg; c.wave.long.fc_Hz = 175e6;
must_fail(@() setup_radar(c), 'RF index');
c = cfg; c.wave.short.codeIndex = 2;
must_fail(@() setup_radar(c), 'codeIndex');
c = cfg; c.udp.vbdr.port = 65536;
must_fail(@() setup_radar(c), 'port');
c = cfg; c.board.operationMode = 2;
must_fail(@() setup_radar(c), 'operationMode');
c = cfg; c.rx.nDdc = c.rx.nDdc + 1;
must_fail(@() setup_radar(c), 'IQ samples');
% Mode 1 needs 2240 IQ samples. Neither a short gate nor a padded packet is valid.
c = cfg; c.modes.active = 1; c = apply_radar_mode(c);
for n = [2221 2239]
    c.rx.nDdc = n;
    must_fail(@() setup_radar(c), 'rxEnd_s');
end
c.rx.clipToRecord = true;
for n = [2221 2239 2241]
    c.rx.nDdc = n;
    must_fail(@() setup_radar(c), '2240 IQ samples');
end
% The last 25 us capture noise. Accept the exact end, reject one us less.
for mode = 0:1
    c = cfg; c.modes.active = mode; c = apply_radar_mode(c);
    ends = [1127 1255];
    c.prf.pri_s = ends(mode+1)*1e-6;
    s = setup_radar(c);
    assert(abs(s.vbdr.noiseEnd_s - c.prf.pri_s) < 1e-12);
    c.prf.pri_s = c.prf.pri_s - 1e-6;
    must_fail(@() setup_radar(c), 'noise gate');
end
c = cfg; c.modes.active = 2; c = apply_radar_mode(c);
must_fail(@() setup_radar(c), 'mode 0');
c = cfg; c.udp.format = 'xyz';
must_fail(@() setup_radar(c), 'udp.format');
fprintf('  TVR format and configuration checks passed\n');
ok = true;
end

function check_counters(hdr, I, Q, v)
for bad = {-1, 0.25, NaN, Inf, 1i, [1 2], '2'}
    h = hdr; h.pulseNumber = bad{1};
    must_fail(@() udp_make_vbdr(h, I, Q, v), 'frame number');
end
for bad = {-1e-7, 65536e-6, NaN, Inf, 1i, [1 2]}
    h = hdr; h.prevPri_s = bad{1};
    must_fail(@() udp_make_vbdr(h, I, Q, v), 'previous PRT');
end
h = hdr; h.pulseNumber = bitshift(uint64(1), 60) + uint64(258);
h.prevPri_s = 65535e-6;
packets = udp_make_vbdr(h, I, Q, v);
assert(isequal(packets{1}([1:4 17 18 25 26]), uint8([2 1 0 0 2 1 255 255])));
h.prevPri_s = 0;
packets = udp_make_vbdr(h, I, Q, v);
assert(all(packets{1}(25:26) == 0));
end

function s = check_recording(cfg, rx, port, ns, lens, code)
% A live PRI, its recording, and both replay tools must agree bit-for-bit,
% including the actual captured IF noise. Use a single pulse and element.
cfg.ant.nElements = 1;
cfg.sim.sectors_deg = [0 0.001];
cfg.targets = make_target('A', 10, 20e3, 0, 1000, 0, 0);
cfg.display.enable = false;
cfg.io.saveRaw = false;
cfg.io.saveDdc = true;
cfg.io.outFolder = tempname();
mkdir(cfg.io.outFolder);
cleaner = onCleanup(@() rmdir(cfg.io.outFolder, 's')); %#ok<NASGU>
cfg.io.ddcFolder = fullfile(cfg.io.outFolder, 'ddc');
cfg.udp.enable = ~isempty(rx);
cfg.udp.vbdr.port = port;
cfg.board.port = port + 1;
results = run_radar_sim(cfg);
assert(results.nProcessed == 1);
s = load(fullfile(cfg.io.ddcFolder, 'ddc_0000001.mat'));
x = s.hdr.spectrum;
assert(isa(x, 'int16') && isequal(size(x), [ns 1]) && any(x(1:12240)) && any(x(12241:end)));
if isempty(rx), return; end
check_frame(rx, s, code);
stats = replay_ddc_udp(cfg.io.ddcFolder, 'format', 'vbdr', 'port', port, 'board', false, 'verbose', false);
assert(stats.nDatagrams == 2 && stats.nBytes == sum(lens));
check_frame(rx, s, code);
sender = fullfile(receiver_dir(), 'build', 'radar_stream_send');
if ispc, sender = [sender '.exe']; end
if exist(sender, 'file')
    [status, msg] = system(sprintf('"%s" "%s" --format vbdr --port %d --no-board --quiet', ...
                                   sender, cfg.io.ddcFolder, port));
    assert(status == 0, '%s', msg);
    check_frame(rx, s, code);
end
end

function check_mixed_replay(rx, port, records)
% A single run switches to the longer IQ datagram and then back. The
% third record has no IF samples and must not reuse either prior spectrum.
folder = tempname();
mkdir(folder);
cleaner = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
modes = [0 1 0];
starts = [0 1185 2470]*1e-6;
previous = [1185 1185 1285]*1e-6;
for k = 1:numel(modes)
    s = records{modes(k)+1};
    s.hdr.pulseNumber = k;
    s.hdr.time_s = starts(k);
    s.hdr.prevPri_s = previous(k);
    s.hdr.rfIndex = 20 + k;
    s.hdr.prfNumber = 100 + k;
    if k == 3, s.hdr = rmfield(s.hdr, 'spectrum'); end
    save_ddc_file(folder, '-v6', s.hdr, s.I, s.Q);
end
for preload = [inf 0]
    stats = replay_ddc_udp(folder, 'format', 'vbdr', 'port', port, 'board', false, ...
                           'verbose', false, 'preloadMB', preload);
    assert(stats.nPri == 3 && stats.nDatagrams == 6 && stats.nBytes == 2*7836 + 9040 + 3*30560);
    for k = 1:numel(modes)
        s = records{modes(k)+1};
        [h, a, b, c] = udp_receive_pulse(rx, 'vbdr');
        assert(abs(h.prevPri_s - previous(k)) < 1e-12);
        assert(h.mode == modes(k) && h.frameNumber == k && h.prfNumber == 100+k);
        assert(h.codeIndex == s.hdr.codeIndex && h.rfIndex == 20+k);
        if k == 3, s.hdr.spectrum(:) = 0; end
        assert(isequal(a, s.I) && isequal(b, s.Q) && isequal(c, s.hdr.spectrum));
    end
end
% A corrupt timestamp must fail before entering the real-time send loop.
s = records{1};
s.hdr.time_s = Inf;
save_ddc_file(folder, '-v6', s.hdr, s.I, s.Q);
must_fail(@() replay_ddc_udp(folder, 'format', 'vbdr', 'port', port, 'board', false, ...
                           'verbose', false), 'finite start time');
fprintf('  TVR mixed-mode DDC replay with full and partial preloading passed\n');
end

function check_loop_timing(rx, port, records)
% A raw recording ends just after the switch to mode 1. Its final header
% describes mode 0's PRT, while the next loop must follow mode 1's PRT.
sender = fullfile(receiver_dir(), 'build', 'radar_stream_send');
if ispc, sender = [sender '.exe']; end
if ~exist(sender, 'file'), return; end
folder = tempname();
mkdir(folder);
cleaner = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
rec = fullfile(folder, 'mixed.rec');
csv = fullfile(folder, 'timing.csv');
fid = fopen(rec, 'wb', 'ieee-le');
closeFile = onCleanup(@() fclose(fid));
for k = 1:2
    d = records{k};
    d.hdr.pulseNumber = k;
    d.hdr.prevPri_s = 1185e-6;
    layout = struct('mode', k-1, 'codeIndex', d.hdr.codeIndex, 'rfIndex', d.hdr.rfIndex);
    packets = udp_make_vbdr(d.hdr, d.I, d.Q, layout);
    for j = [2 1]                             % IF first in both modes
        fwrite(fid, numel(packets{j}), 'uint32');
        fwrite(fid, packets{j}, 'uint8');
    end
end
clear closeFile
[status, msg] = system(sprintf(['"%s" "%s" --format vbdr --port %d --no-board ', ...
                               '--loops 2 --timing-csv "%s" --quiet'], sender, rec, port, csv));
assert(status == 0, '%s', msg);
timing = dlmread(csv, ',', 1, 0);
assert(all(abs(diff(timing(:,2)).' - [1185 1285 1185]*1e-6) < 2e-8));
previous = [1185 1185 1285 1185]*1e-6;
for k = 1:4
    h = udp_receive_pulse(rx, 'vbdr');
    assert(h.frameNumber == k && h.mode == mod(k-1,2) && abs(h.prevPri_s - previous(k)) < 1e-12);
end
fprintf('  TVR mixed-mode loop timing and previous PRT passed\n');
end

function check_rddc_replay(rx, port)
% Mode 1 forwards all IQ samples of element 1 without shifting the zero delay.
folder = tempname();
mkdir(folder);
cleaner = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
cfg = radar_config();
cfg.modes.active = 1;
cfg = apply_radar_mode(cfg);
cfg.udp.format = 'rddc';
cfg.wave.long.fc_Hz = 178e6;
sys = setup_radar(cfg);
hdr = pulse_header(sys, pulse_schedule(sys), 1);
assert(isequal(hdr.longDdcIdx, [251 2240]));
I = int16([(1:2240)' (2240:-1:1)']);
save_ddc_file(folder, '-v6', hdr, I, -I);
stats = replay_ddc_udp(folder, 'format', 'vbdr', 'port', port, 'board', false, 'verbose', false);
assert(stats.nDatagrams == 2 && stats.nBytes == 9040+30560);
check_rddc_frame(rx, I);
sender = fullfile(receiver_dir(), 'build', 'radar_stream_send');
if ispc, sender = [sender '.exe']; end
if exist(sender, 'file')
    [status, msg] = system(sprintf('"%s" "%s" --format vbdr --port %d --no-board --quiet', sender, folder, port));
    assert(status == 0, '%s', msg);
    check_rddc_frame(rx, I);
end
save_ddc_file(folder, '-v6', hdr, I(1:2221,:), -I(1:2221,:));
must_fail(@() replay_ddc_udp(folder, 'format', 'vbdr', 'port', port, 'board', false, ...
                           'verbose', false), '1939 or 2240 I/Q samples');
fprintf('  Mode 1 RDDC replay preserves all 2240 IQ samples and rejects a shorter record: PASS\n');
end

function check_rddc_frame(rx, I)
[h, a, b, c] = udp_receive_pulse(rx, 'vbdr');
assert(h.mode == 1 && h.rfIndex == 28 && abs(h.prevPri_s - 1285e-6) < 1e-12);
assert(isequal(a, I(:,1)) && isequal(b, -a) && numel(c) == 15240 && all(c == 0));
end

function check_frame(rx, s, code)
[h, a, b, c] = udp_receive_pulse(rx, 'vbdr');
assert(h.codeIndex == code && h.rfIndex == 28 && h.frameNumber == s.hdr.pulseNumber);
assert(isequal(a, s.I) && isequal(b, s.Q) && isequal(c, s.hdr.spectrum));
end

function must_fail(f, pattern)
try
    f();
catch err
    assert(~isempty(strfind(err.message, pattern)), 'Unexpected error: %s', err.message);
    return
end
error('Expected an error containing "%s".', pattern);
end
