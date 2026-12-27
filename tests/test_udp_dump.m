function ok = test_udp_dump()
%TEST_UDP_DUMP  Loopback signed DDC values and diagnostics even for ignored packets.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));
folder = tempname();
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
cfg = radar_config();
assert(~cfg.udp.dump.enable && cfg.udp.dump.maxPris == -1 && isempty(udp_dump_folder(cfg)));
assert(isempty(udp_dump_folder(struct())));
bad = cfg;
bad.udp.dump.enable = 2;
invalid_setting(bad, 'cfg.udp.dump.enable');
bad.udp.dump.enable = true;
for value = [false true]
    bad.udp.dump.maxPris = value;
    [path, limit] = udp_dump_folder(bad);
    assert(isequal(limit, double(value)) && isempty(path) == ~value);
end
for limit = {-2, 0.5, 2^31, [1 2], [true false], NaN, Inf, '1'}
    bad.udp.dump.maxPris = limit{1};
    invalid_setting(bad, 'cfg.udp.dump.maxPris');
end
bad.udp.dump = rmfield(bad.udp.dump, 'maxPris');
[legacyFolder, legacyLimit] = udp_dump_folder(bad);
assert(strcmp(legacyFolder, bad.udp.dump.folder) && legacyLimit == -1);
for path = {' ', ['log' char(10)], repmat('x', 1, 1024)}
    bad.udp.dump.folder = path{1};
    invalid_setting(bad, 'cfg.udp.dump.folder');
end
cfg.udp.dump.folder = fullfile(folder, 'UDP captures');
cfg.udp.host = '127.0.0.1';
cfg.udp.format = 'rddc';
cfg.udp.payloadBytes = 12000; % also send unmodified VBDR datagrams on this socket
% Parallel test sessions may already have the first port open.
for port = 50771:50780
    cfg.udp.port = port;
    try
        rx = udp_receiver_open(port, 1, cfg);
        break
    catch err
        if port == 50780, rethrow(err); end
    end
end
tx = udp_sender_open(cfg.udp);
sender = onCleanup(@() udp_sender_close(tx)); %#ok<NASGU>
hdr = struct('pulseNumber', 34, 'scanNumber', 2, 'antennaAz_deg', 90, 'staggerIndex', 3, ...
             'time_s', 1.25, 'ddcFs_Hz', 2e6, 'ddcT0_s', 0, 'shortDdcIdx', [1 2], ...
             'longDdcIdx', [3 4], 'pri_s', 1200e-6);
I = int16([-32768 5; -2 6; 3 7; -4 8]);
Q = -I;
p = udp_make_packets(hdr, I, Q, 16);
udp_send_packets(tx, [{uint8([1 2 3])}, p]);
[h, a, b] = udp_receive_pulse(rx);
assert(h.pulseNumber == 34 && isequal(a, I) && isequal(b, Q));
assert(isempty(rx.dump) && ~exist(cfg.udp.dump.folder, 'dir'));
if strcmp(rx.kind, 'java'), rx.obj.close(); end
clear rx
cfg.udp.dump.enable = true;
cfg.udp.dump.maxPris = 0;
rx = udp_receiver_open(cfg.udp.port, 1, cfg);
udp_send_packets(tx, p);
[h, a, b] = udp_receive_pulse(rx);
assert(h.pulseNumber == 34 && isequal(a, I) && isequal(b, Q));
assert(isempty(rx.dump) && ~exist(cfg.udp.dump.folder, 'dir'));
if strcmp(rx.kind, 'java'), rx.obj.close(); end
clear rx
cfg.udp.dump.maxPris = -1;
rx = udp_receiver_open(cfg.udp.port, 0.3, cfg);
session = rx.dump.folder;
assert(strcmp(session, fullfile(cfg.udp.dump.folder, 'capture_0001')));

% Foreign, truncated, misaligned, impossible allocation, invalid index and
% out-of-range sample, then reordered data, a duplicate and a conflict.
foreign = p{1}; foreign(1:4) = 0;
huge = p{1}; huge(25:28) = 255;
badIndex = p{1}; badIndex(17) = 2;
badStart = p{1}; badStart(29) = 5;
conflict = p{1}; conflict(19) = 3;
packets = {p{1}(1:8), p{1}(1:64), p{1}(1:65), p{1}(1:end-1), huge, ...
           badIndex, badStart, p{2}, p{2}, conflict, p{1}};
udp_send_packets(tx, [{uint8([0 1 255]), foreign}, packets]);
[h, a, b] = udp_receive_pulse(rx);
assert(h.pulseNumber == 34 && isequal(a, I) && isequal(b, Q));
s = check_packets(session, 'unknown_0000000001.txt', {uint8([0 1 255])}, 64);
expect(s, 'truncated header: bytes=3 expected>=64');
s = check_packets(session, 'unknown_0000000002.txt', {foreign}, 64);
expect(s, 'magic=0x00000000 expected=0x52444443');
s = check_packets(session, 'rddc_pri_0000000034.txt', packets, 64);
expect(s, 'sequence=3 protocol=RDDC bytes=8 status=rejected', 'status=duplicate', ...
       'status=inconsistent header', 'status=complete', 'packetIndex=1', ...
       '[0] I=-32768 Q=32767', '[4] I=5 Q=-5', sprintf('DDC data\n-32768\n32767\n-2\n2\n3\n-3\n-4\n4\n\n'));

% Some socket implementations cannot deliver a zero-byte UDP datagram.
% Exercise its formatting directly, including both exact line endings.
rx.dump.append('rddc', [], 'rejected', uint8([]), 'empty datagram');
s = fileread(fullfile(session, sprintf('unknown_%010u.txt', rx.dump.sequence)));
expect(s, sprintf('Partial header:\nDDC data\n\n'));

% Repeated coverage under different indices must never return padded data.
overlap = p{2}; overlap(29) = 0;
hdr.pulseNumber = 35;
next = udp_make_packets(hdr, I, Q, 16);
udp_send_packets(tx, [{p{1}, overlap}, next]);
h = udp_receive_pulse(rx);
assert(h.pulseNumber == 35);
expect(fileread(fullfile(session, 'rddc_pri_0000000034.txt')), 'status=incomplete', 'overlap');

% IF first, bad marker, odd length and shared header mismatch in both modes.
% Test both the configured default and an explicit format on the same socket.
if strcmp(rx.kind, 'java'), rx.obj.close(); end
clear rx
cfg.udp.format = 'vbdr';
rx = udp_receiver_open(cfg.udp.port, 1, cfg);
session = rx.dump.folder;
assert(strcmp(session, fullfile(cfg.udp.dump.folder, 'capture_0002')));
for mode = 0:1
    v = udp_vbdr_layout(mode);
    hdr.pulseNumber = 2^32 - 1 + mode;
    hdr.ddcT0_s = v.ddcT0_s;
    hdr.spectrum = int16((-1:-1:-v.nSpectrum)');
    x = int16((1:v.nDdc)');
    board = struct('mode', mode, 'codeIndex', 2, 'rfIndex', 22);
    q = udp_make_vbdr(hdr, x, -x, board);
    bad = q{1}; bad(23:24) = 0; bad(37:80) = 212:255;
    conflict = q{1}; conflict(33) = 1;
    packets = {q{1}(1:16), q{2}, bad, q{1}(1:end-1), conflict, q{1}};
    udp_send_packets(tx, packets);
    if mode == 0
        [h, a, b, y] = udp_receive_pulse(rx);
    else
        [h, a, b, y] = udp_receive_pulse(rx, 'vbdr');
    end
    assert(h.mode == mode && isequal(a, x) && isequal(b, -x) && isequal(y, hdr.spectrum));
    s = check_packets(session, sprintf('vbdr_pri_%010u.txt', h.frameNumber), packets, 80);
    expect(s, 'truncated header: bytes=16 expected>=80', 'subchannel=1 (IF)', '[0] IF=-1', 'marker=0x0000 expected=0x5555', ...
           'status=inconsistent header', 'subchannel=0 (IQ)', '[0] I=1 Q=-1', 'status=complete', ...
           sprintf('DDC data\n-1\n-2\n'), sprintf('DDC data\n1\n-1\n2\n-2\n'));
end

% Missing packet at rollover to a new PRI, late packet, then a timeout.
hdr.pulseNumber = 36;
last = udp_make_packets(hdr, I, Q, 16);
udp_send_packets(tx, {next{1}, last{1}, next{2}, last{2}});
h = udp_receive_pulse(rx, 'rddc');
assert(h.pulseNumber == 36);
expect(fileread(fullfile(session, 'rddc_pri_0000000035.txt')), 'status=late', ...
       'PRI incomplete: received=1 expected=2 missing indices (zero-based): 1');
udp_send_datagram(tx, last{2});
expect_timeout(rx);
expect(fileread(fullfile(session, 'rddc_pri_0000000036.txt')), 'missing indices (zero-based): 0 (timeout)');

% Sessions never overwrite previous files. Losing write access must not
% prevent delivery even when the dump fails after the socket has opened.
if strcmp(rx.kind, 'java'), rx.obj.close(); end
clear rx
cfg.udp.format = 'rddc';
rx = udp_receiver_open(cfg.udp.port, 1, cfg);
assert(strcmp(rx.dump.folder, fullfile(cfg.udp.dump.folder, 'capture_0003')));
rmdir(rx.dump.folder);
lastwarn('');
udp_send_packets(tx, p);
[h, a, b] = udp_receive_pulse(rx);
[~, id] = lastwarn();
assert(strcmp(id, 'udp:dump') && isempty(rx.dump.folder));
assert(h.pulseNumber == 34 && isequal(a, I) && isequal(b, Q));
if strcmp(rx.kind, 'java'), rx.obj.close(); end
clear rx
hdr.pulseNumber = 34;
check_limits(cfg, tx, p, next, last, udp_make_vbdr(hdr, x, -x, board));
ok = true;
fprintf('RDDC and VBDR PRI dumps, capture limits, signed DDC data and errors passed\n');
end

function expect_timeout(rx)
try
    udp_receive_pulse(rx, 'rddc');
    error('Expected receiver timeout.');
catch err
    expect(err.message, 'udp_receive_pulse: timeout');
end
end

function check_limits(cfg, tx, p, next, last, vbdr)
% RDDC and VBDR with the same counter are distinct. Limit unknown files
% separately and finish the final frame, even when IF arrives first.
cfg.udp.dump.maxPris = 2;
rx = udp_receiver_open(cfg.udp.port, 0.3, cfg);
session = rx.dump.folder;
unknown = uint8([1 2 3]);
udp_send_packets(tx, {unknown, unknown, unknown});
expect_timeout(rx);
assert(numel(dir(fullfile(session, '*.txt'))) == 2);
udp_send_packets(tx, p);
h = udp_receive_pulse(rx);
assert(h.pulseNumber == 34);
packets = {vbdr{2}, vbdr{2}, vbdr{1}};
udp_send_packets(tx, packets);
[h, x, y, z] = udp_receive_pulse(rx, 'vbdr');
assert(h.frameNumber == 34 && x(1) == 1 && y(1) == -1 && z(1) == -1);
udp_send_packets(tx, vbdr);
[h, a, b, c] = udp_receive_pulse(rx, 'vbdr');
assert(h.frameNumber == 34 && isequal(a, x) && isequal(b, y) && isequal(c, z));
assert(strcmp(rx.dump.folder, session) && numel(dir(fullfile(session, '*.txt'))) == 4);
assert(numel(dir(fullfile(session, 'unknown_*.txt'))) == 2);
expect(check_packets(session, 'rddc_pri_0000000034.txt', p, 64), 'sequence=4 ');
expect(check_packets(session, 'vbdr_pri_0000000034.txt', packets, 80), 'status=complete');
if strcmp(rx.kind, 'java'), rx.obj.close(); end
clear rx

% A rejected header identifies PRI 35 before 34 completes. Late packets
% and duplicates still use their original files. A stray rejected packet
% for 36 must not cut off the last packet of 35.
rx = udp_receiver_open(cfg.udp.port, 1, cfg);
session = rx.dump.folder;
early = next{1}(1:8);
udp_send_packets(tx, [{p{1}, early, p{2}, next{1}, p{1}, last{1}(1:8), next{1}, next{2}, unknown}, next, last]);
for id = [34 35 35 36]
    [h, a, b] = udp_receive_pulse(rx);
    assert(h.pulseNumber == id && a(1) == -32768 && b(1) == 32767);
end
assert(numel(dir(fullfile(session, '*.txt'))) == 2);
expect(check_packets(session, 'rddc_pri_0000000034.txt', [p, p(1)], 64), 'status=late');
s = check_packets(session, 'rddc_pri_0000000035.txt', [{early}, next(1), next], 64);
expect(s, 'status=rejected', 'status=duplicate', 'status=complete');
if strcmp(rx.kind, 'java'), rx.obj.close(); end
clear rx

% An incomplete PRI consumes one slot. A timeout ends capture immediately.
cfg.udp.dump.maxPris = 1;
rx = udp_receiver_open(cfg.udp.port, 0.3, cfg);
session = rx.dump.folder;
udp_send_datagram(tx, p{1});
expect_timeout(rx);
udp_send_packets(tx, [{unknown}, p]);
h = udp_receive_pulse(rx);
assert(h.pulseNumber == 34 && numel(dir(fullfile(session, '*.txt'))) == 1);
s = fileread(fullfile(session, 'rddc_pri_0000000034.txt'));
assert(numel(strfind(s, 'Datagram sequence=')) == 1);
expect(s, 'missing indices (zero-based): 1 (timeout)');
if strcmp(rx.kind, 'java'), rx.obj.close(); end
clear rx

% Also end on a summary during reassembly, invalid coverage, or the next
% distinct ID when only malformed packets arrived for the first one.
overlap = p{2}; overlap(29) = 0;
cases = {{p{1}}, {p{1}, overlap}, {p{1}(1:8)}};
messages = {'PRI incomplete: received=1 expected=2', 'status=incomplete', 'status=rejected'};
for k = 1:numel(cases)
    rx = udp_receiver_open(cfg.udp.port, 1, cfg);
    session = rx.dump.folder;
    udp_send_packets(tx, cases{k});
    if k == 2, udp_send_datagram(tx, unknown); end
    udp_send_packets(tx, [next, {unknown}, p]);
    h = udp_receive_pulse(rx);
    assert(h.pulseNumber == 35);
    h = udp_receive_pulse(rx);
    assert(h.pulseNumber == 34);
    assert(numel(dir(fullfile(session, '*.txt'))) == 1);
    s = fileread(fullfile(session, 'rddc_pri_0000000034.txt'));
    assert(numel(strfind(s, 'Datagram sequence=')) == numel(cases{k}));
    expect(s, messages{k});
    if strcmp(rx.kind, 'java'), rx.obj.close(); end
    clear rx
end
end

function s = check_packets(folder, name, expected, header)
% Compare the entire block, including the final empty line, for each datagram.
s = fileread(fullfile(folder, name));
starts = [strfind(s, 'Datagram sequence=') numel(s)+1];
assert(numel(starts) == numel(expected)+1);
for k = 1:numel(expected)
    record = s(starts(k):starts(k+1)-1);
    pkt = expected{k};
    if numel(pkt) < header
        expect(record, ['Partial header:' sprintf(' %02X', pkt) newline 'DDC data' newline]);
    elseif mod(numel(pkt), 2)
        expect(record, sprintf('ERROR: trailing payload byte=0x%02X (incomplete int16)\nDDC data\n', pkt(end)));
    end
    if header == 80 && numel(pkt) >= 80
        expect(record, ['  36-79  reserved:' sprintf(' %02X', pkt(37:80)) newline]);
    end
    values = double(pkt(header+1:2:end-1)) + 256*double(pkt(header+2:2:end));
    values(values >= 32768) = values(values >= 32768) - 65536;
    pos = strfind(record, [newline 'DDC data' newline]);
    assert(isscalar(pos));
    if isempty(values)
        assert(strcmp(record(pos:end), sprintf('\nDDC data\n\n')));
    else
        assert(strcmp(record(pos:end), [newline 'DDC data' newline sprintf('%d\n', values) newline]));
    end
end
end

function invalid_setting(cfg, field)
try
    udp_dump_folder(cfg);
catch err
    expect(err.message, field);
    return
end
error('Expected rejection of invalid %s.', field);
end

function expect(s, varargin)
for k = 1:numel(varargin)
    assert(~isempty(strfind(s, varargin{k})), 'Missing text: %s', varargin{k}); %#ok<STREMP>
end
end
