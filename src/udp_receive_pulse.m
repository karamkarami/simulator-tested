function [hdr, I, Q, spectrum] = udp_receive_pulse(rx, format)
%UDP_RECEIVE_PULSE  Receive and reassemble the DDC output of one PRI sent by udp_send_pulse.m.
%   [hdr, I, Q] = UDP_RECEIVE_PULSE(rx) reads datagrams from the receiver
%   rx (see udp_receiver_open.m) until all packets of one PRI have arrived.
%   With no format argument the receiver uses cfg.udp.format (default RDDC).
%   Packets of a newer PRI restart the reassembly. I and Q are int16
%   [nSamples x nChannels]. This function is a reference implementation of
%   the stream format for a receiver.
%   [hdr, I, Q, spectrum] = UDP_RECEIVE_PULSE(rx, 'vbdr') reads one
%   TVR frame in either packet order. I and Q are baseband column vectors,
%   spectrum is the real IF column (empty for RDDC). Only the previous PRT
%   is on the wire, so hdr.prevPri_s does not imply the current PRI.
%   A receiver opened with cfg.udp.dump.enable writes each datagram, even
%   when invalid, under rx.dump.folder before continuing or returning.

dump = [];
if isfield(rx, 'dump'), dump = rx.dump; end
if nargin < 2
    format = 'rddc';
    if isfield(rx, 'format'), format = rx.format; end
end
tvr = strcmpi(format, 'vbdr');
if tvr
    format = 'vbdr';
    params = cell(1, 2);
    layouts = [udp_vbdr_layout(0), udp_vbdr_layout(1)];
else
    format = 'rddc';
end
frame = [];
while isempty(frame) || received < count
    [pkt, timedOut] = read_datagram(rx);
    if timedOut
        if ~isempty(dump) && ~isempty(frame)
            dump.incomplete(format, frame, parts, 'timeout');
        end
        error('udp_receive_pulse: timeout');
    end
    if tvr
        [p, reason] = parse_vbdr(pkt, layouts);
    else
        [p, reason] = parse_rddc(pkt);
    end

    if ~isempty(reason)
        status = 'rejected';
    elseif ~isempty(frame) && mod(p.id - frame, 2^32) >= 2^31
        status = 'late';
    else
        if isempty(frame) || p.id ~= frame
            if ~isempty(dump) && ~isempty(frame)
                dump.incomplete(format, frame, parts, 'new PRI');
            end
            frame = p.id;
            common = p.common;
            count = p.count;
            received = 0;
            parts = cell(1, count);
            if ~tvr
                first = zeros(1, count);
                sizes = zeros(1, count);
                total = 0;
            end
        end
        j = p.index + 1;
        if ~isequal(p.common, common)
            status = 'inconsistent header';
            reason = 'Shared header fields differ from the first accepted packet.';
        elseif ~isempty(parts{j})
            status = 'duplicate';
        elseif ~tvr && total + numel(p.payload) > p.bytes
            status = 'rejected';
            reason = 'Combined payload exceeds the declared PRI size.';
        else
            parts{j} = p.payload;
            if tvr
                params{j} = p.params;
            else
                first(j) = p.offset;
                sizes(j) = numel(p.payload);
                total = total + sizes(j);
            end
            received = received + 1;
            status = 'accepted';
        end
    end
    if ~isempty(frame) && received == count
        status = 'complete';
        if ~tvr
            % Check coverage before allocating a contiguous PRI from
            % untrusted sizes. Offsets may arrive in any order.
            [offsets, order] = sort(first);
            if offsets(1) ~= 0 || ~isequal(cumsum(sizes(order)), [offsets(2:end) p.bytes])
                status = 'incomplete';
                reason = 'RDDC payloads leave gaps or overlap.';
                frame = [];
            end
        end
    end
    if ~isempty(dump), dump.append(format, p.id, status, pkt, reason); end
end

if tvr
    I = parts{1}(1:2:end).';
    Q = parts{1}(2:2:end).';
    spectrum = parts{2}.';
    hdr.frameNumber   = frame;
    hdr.pulseNumber   = frame;
    hdr.mode          = p.mode;
    hdr.nPackets      = 2;
    hdr.prfNumber     = params{1}(1);
    hdr.antennaAz_deg = params{1}(2) * 360 / 65536;
    hdr.marker        = params{1}(4);
    hdr.prevPri_s     = params{1}(5) * 1e-6;
    hdr.codeIndex     = params{1}(9);
    hdr.rfIndex       = params{1}(10);
    hdr.params        = params{1};
    hdr.params2       = params{2};
else
    iq = reshape(typecast([parts{order}], 'int16'), 2, []);
    I = reshape(iq(1, :), p.nSamples, p.nChannels);
    Q = reshape(iq(2, :), p.nSamples, p.nChannels);
    spectrum = [];
    hdr.pulseNumber   = frame;
    hdr.scanNumber    = double(typecast(pkt(9:12), 'uint32'));
    hdr.antennaAz_deg = double(typecast(pkt(13:16), 'single'));
    hdr.staggerIndex  = double(typecast(pkt(23:24), 'uint16'));
    hdr.time_s        = typecast(pkt(33:40), 'double');
    hdr.ddcFs_Hz      = double(typecast(pkt(41:44), 'single'));
    hdr.ddcT0_s       = double(typecast(pkt(45:48), 'single'));
    hdr.shortDdcIdx   = double(typecast(pkt(49:56), 'uint32'));
    hdr.longDdcIdx    = double(typecast(pkt(57:64), 'uint32'));
end
end

function [p, reason] = parse_rddc(pkt)
p.id = [];
reason = '';
if numel(pkt) >= 8 && typecast(pkt(1:4), 'uint32') == hex2dec('52444443')
    p.id = double(typecast(pkt(5:8), 'uint32'));
end
if numel(pkt) < 64
    reason = sprintf('truncated header: bytes=%u expected>=64', numel(pkt));
    return
elseif isempty(p.id)
    reason = sprintf('magic=0x%08X expected=0x52444443', typecast(pkt(1:4), 'uint32'));
    return
end
w = double(typecast(pkt(17:22), 'uint16'));
p.index = w(1);
p.count = w(2);
p.nChannels = w(3);
p.nSamples = double(typecast(pkt(25:28), 'uint32'));
p.offset = 4 * double(typecast(pkt(29:32), 'uint32'));
p.bytes = 4 * p.nSamples * p.nChannels;
p.payload = pkt(65:end);
p.common = pkt([1:16 19:28 33:64]); % exclude packet index and first sample
if p.index >= p.count
    reason = 'packetIndex must be less than packetCount.';
elseif p.bytes == 0 || p.bytes > 256*2^20
    reason = 'Invalid PRI size (nonzero channels and samples required, 256 MiB maximum).';
elseif isempty(p.payload) || mod(numel(p.payload), 4)
    reason = 'Payload must contain whole I/Q pairs.';
elseif p.offset + numel(p.payload) > p.bytes
    reason = 'firstSample and payload extend beyond the PRI.';
end
end

function [p, reason] = parse_vbdr(pkt, layouts)
p.id = [];
reason = '';
if numel(pkt) >= 4
    p.id = double(pkt(1:4)) * [1; 256; 65536; 16777216];
end
if numel(pkt) < 80
    reason = sprintf('truncated header: bytes=%u expected>=80', numel(pkt));
    return
elseif mod(numel(pkt), 2)
    reason = 'Odd byte count in 16-bit VBDR datagram.';
    return
end
words = bitor(uint16(pkt(1:2:end)), bitshift(uint16(pkt(2:2:end)), 8));
meta = double(words(1:8));
par = double(words(9:40));
if meta(5) ~= 1
    reason = sprintf('channel=%u expected=1', meta(5));
elseif meta(6) > 1
    reason = sprintf('subchannel=%u expected=0 or 1', meta(6));
elseif meta(8) ~= numel(pkt)
    reason = sprintf('totalBytes=%u received=%u', meta(8), numel(pkt));
elseif par(4) ~= hex2dec('5555')
    reason = sprintf('marker=0x%04X expected=0x5555', par(4));
elseif par(9) > 3 || par(10) > 50
    reason = 'Expected codeIndex=0..3 and rfIndex=0..50.';
else
    if meta(6) == 0
        m = find([layouts.nDdc] == meta(7));
    else
        m = find([layouts.nSpectrum] == meta(7));
    end
    if isempty(m) || layouts(m).packetBytes(meta(6)+1) ~= numel(pkt)
        reason = 'Invalid VBDR sampleCount or payload size for modes 0 and 1.';
        return
    end
    p.count = 2;
    p.index = meta(6);
    p.mode = layouts(m).mode;
    p.params = par;
    p.common = [m par([1 2 5 9 10])];
    p.payload = typecast(words(41:end), 'int16');
end
end

function [pkt, timedOut] = read_datagram(rx)
% One datagram as a uint8 row vector (empty on timeout).
timedOut = true;
switch rx.kind
    case 'matlab'
        dg = read(rx.obj, 1, 'uint8');
        if isempty(dg), pkt = []; return; end
        pkt = uint8(dg.Data);
    case 'octave'
        t0 = tic;
        while rx.obj.NumBytesAvailable == 0 && toc(t0) < rx.timeout_s
            pause(0.001);
        end
        if rx.obj.NumBytesAvailable == 0, pkt = []; return; end
        pkt = uint8(read(rx.obj, rx.obj.NumBytesAvailable, 'uint8'));
    case 'java'
        dp = javaObject('java.net.DatagramPacket', zeros(1, 65536, 'int8'), 65536);
        try
            rx.obj.receive(dp);
        catch
            pkt = []; return;                          % timeout
        end
        data = typecast(int8(dp.getData()), 'uint8');
        pkt = data(1:dp.getLength());
end
timedOut = false;
pkt = pkt(:).';
end
