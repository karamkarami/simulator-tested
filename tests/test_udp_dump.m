function ok = test_udp_dump()
%TEST_UDP_DUMP  Loopback signed DDC values and diagnostics even for ignored packets.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));
folder = tempname();
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
cfg = radar_config();
assert(~cfg.udp.dump.enable && isempty(udp_dump_folder(cfg)));
assert(isempty(udp_dump_folder(struct())));
bad = cfg;
bad.udp.dump.enable = 2;
invalid_setting(bad, 'cfg.udp.dump.enable');
bad.udp.dump.enable = true;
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
try
    udp_receive_pulse(rx, 'rddc');
    error('Expected receiver timeout.');
catch err
    expect(err.message, 'udp_receive_pulse: timeout');
end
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
ok = true;
fprintf('RDDC and VBDR PRI dumps, signed DDC data, rejected packets, timeout and write failure passed\n');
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
