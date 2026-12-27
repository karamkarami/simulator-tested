classdef UdpPriDump < handle
    %UDPPRIDUMP  Per-receiver journal. Keep the sequence number across PRI reads.
    properties (SetAccess = private)
        folder = ''
        sequence = 0
    end

    properties (Access = private)
        remaining = -1
        unknownRemaining = -1
        newestPri = ''
        stopped = false
    end

    methods
        function obj = UdpPriDump(root, maxPris)
            if nargin >= 2
                if maxPris == 0, return; end
                obj.remaining = maxPris;
                obj.unknownRemaining = maxPris;
            end
            try
                n = 1;
                while true
                    session = fullfile(root, sprintf('capture_%04u', n));
                    [ok, msg] = mkdir(session);
                    if ok && isempty(msg), obj.folder = session; return; end
                    if ~exist(session, 'dir'), error('%s', msg); end
                    n = n + 1;
                end
            catch err
                warning('udp:dump', 'Cannot create UDP dump in %s. Capture disabled. %s', root, err.message);
            end
        end

        function incomplete(obj, protocol, id, parts, cause)
            if obj.stopped || isempty(obj.folder), return; end
            missing = find(cellfun(@isempty, parts)) - 1;
            line = sprintf('PRI incomplete: received=%u expected=%u missing indices (zero-based):%s (%s)', ...
                    numel(parts)-numel(missing), numel(parts), sprintf(' %u', missing), cause);
            obj.append(protocol, id, line);
        end

        function append(obj, protocol, id, status, pkt, reason, activeId)
            % With no datagram, append a summary for a previously seen PRI.
            if obj.stopped || isempty(obj.folder), return; end
            try
                summary = nargin < 5;
                if ~summary, obj.sequence = obj.sequence + 1; end
                if isempty(id)
                    % Unidentifiable packets have a separate allowance.
                    if obj.unknownRemaining == 0, return; end
                    if obj.unknownRemaining > 0, obj.unknownRemaining = obj.unknownRemaining - 1; end
                    name = sprintf('unknown_%010u.txt', obj.sequence);
                else
                    name = sprintf('%s_pri_%010u.txt', protocol, id);
                end
                path = fullfile(obj.folder, name);
                if ~isempty(id) && obj.remaining >= 0
                    % The session's files identify earlier PRIs without an
                    % in-memory list. The most recent new ID is the fast path.
                    if ~strcmp(name, obj.newestPri) && ~exist(path, 'file')
                        if obj.remaining == 0
                            % A stray packet for an unrelated ID does not end
                            % the PRI that the receiver is still assembling.
                            if nargin >= 7 && ~isempty(activeId) && id ~= activeId, return; end
                            obj.stopped = true;
                            return
                        end
                        obj.newestPri = name;
                        obj.remaining = obj.remaining - 1;
                    end
                    % Write the final packet or summary, then ignore all input.
                    obj.stopped = obj.remaining == 0 && strcmp(name, obj.newestPri) && ...
                        (summary || strcmp(status, 'complete') || strcmp(status, 'incomplete'));
                end
                if summary
                    record = sprintf('%s\n\n', status);
                else
                    record = sprintf('Datagram sequence=%u protocol=%s bytes=%u status=%s\n', ...
                                     obj.sequence, upper(protocol), numel(pkt), status);
                    if ~isempty(reason), record = [record 'ERROR: ' reason newline]; end
                    record = [record describe(protocol, pkt) ddc_data(protocol, pkt)];
                end
                [fid, msg] = fopen(path, 'ab');
                if fid < 0, error('%s: %s', path, msg); end
                try
                    count = fwrite(fid, record, 'char');
                catch err
                    fclose(fid);
                    rethrow(err);
                end
                if fclose(fid) ~= 0 || count ~= numel(record)
                    error('Could not write all bytes to %s.', path);
                end
            catch err
                obj.folder = '';
                warning('udp:dump', 'UDP capture disabled. %s', err.message);
            end
        end
    end
end

function text = ddc_data(protocol, pkt)
% Report complete little-endian words in arrival order, even on a bad packet.
header = 64;
if strcmp(protocol, 'vbdr'), header = 80; end
text = '';
if numel(pkt) < header
    partial = '';
    if ~isempty(pkt), partial = sprintf(' %02X', pkt); end
    text = ['Partial header:' partial newline];
elseif mod(numel(pkt), 2)
    text = sprintf('ERROR: trailing payload byte=0x%02X (incomplete int16)\n', pkt(end));
end
lines = '';
if numel(pkt) >= header + 2
    words = bitor(uint16(pkt(header+1:2:end-1)), bitshift(uint16(pkt(header+2:2:end)), 8));
    lines = sprintf('%d\n', typecast(words, 'int16'));
end
text = [text 'DDC data' newline lines newline];
end

function text = describe(protocol, pkt)
% Decode even a rejected packet. Never use an advertised length for indexing.
text = '';
if strcmp(protocol, 'rddc')
    if numel(pkt) < 64
        if numel(pkt) >= 4
            text = sprintf('  00  magic=0x%08X\n', typecast(pkt(1:4), 'uint32'));
        end
        if numel(pkt) >= 8
            text = [text sprintf('  04  pulseNumber=%u\n', typecast(pkt(5:8), 'uint32'))];
        end
        return
    end
    first = double(typecast(pkt(29:32), 'uint32'));
    text = sprintf(['RDDC header (64 bytes, little-endian, decimal byte offsets)\n  00  magic=0x%08X\n  04  pulseNumber=%u\n' ...
        '  08  scanNumber=%u\n  12  antennaAz_deg=%.9g\n  16  packetIndex=%u\n  18  packetCount=%u\n' ...
        '  20  nChannels=%u\n  22  staggerIndex=%u\n  24  nSamples=%u\n  28  firstSample=%u\n' ...
        '  32  time_s=%.17g\n  40  ddcFs_Hz=%.9g\n  44  ddcT0_s=%.9g\n' ...
        '  48  shortFirst=%u\n  52  shortLast=%u\n  56  longFirst=%u\n  60  longLast=%u\n'], ...
        typecast(pkt(1:12), 'uint32'), typecast(pkt(13:16), 'single'), typecast(pkt(17:24), 'uint16'), ...
        typecast(pkt(25:32), 'uint32'), typecast(pkt(33:40), 'double'), typecast(pkt(41:48), 'single'), ...
        typecast(pkt(49:64), 'uint32'));
    offset = 64;
else
    if numel(pkt) < 16
        if numel(pkt) >= 4
            text = sprintf('  00  frameNumber=%u\n', typecast(pkt(1:4), 'uint32'));
        end
        return
    end
    w = double(typecast(pkt(1:16), 'uint16'));
    names = {'IQ', 'IF', 'unknown'};
    text = sprintf(['VBDR header (80 bytes, little-endian, decimal byte offsets)\n  00  frameNumber=%u\n  04  test=%u %u\n' ...
        '  08  channel=%u\n  10  subchannel=%u (%s)\n  12  sampleCount=%u\n  14  totalBytes=%u\n'], ...
        w(1)+65536*w(2), w(3:6), names{min(w(6)+1,3)}, w(7:8));
    if numel(pkt) < 80, return; end
    par = double(typecast(pkt(17:80), 'uint16'));
    text = [text sprintf(['  16  prfNumber=%u\n  18  azimuthRaw=%u antennaAz_deg=%.9g\n  20  test=%u\n' ...
        '  22  marker=0x%04X\n  24  prevPrt_us=%u\n  26  test=%u %u %u\n' ...
        '  32  codeIndex=%u\n  34  rfIndex=%u\n'], ...
        par(1:2), par(2)*360/65536, par(3:10)) ...
        '  36-79  reserved:' sprintf(' %02X', pkt(37:80)) newline];
    if w(6) == 1
        n = min(8, floor((numel(pkt)-80)/2));
        if n
            y = double(typecast(pkt(81:80+2*n), 'int16'));
            text = [text sprintf('IF preview\n') sprintf('  [%u] IF=%d\n', [0:n-1; y])];
        end
        return
    elseif w(6) ~= 0
        return
    end
    offset = 80;
    first = 0;
end
n = min(8, floor((numel(pkt)-offset)/4));
if n
    y = double(typecast(pkt(offset+1:offset+4*n), 'int16'));
    text = [text sprintf('IQ preview\n') sprintf('  [%u] I=%d Q=%d\n', ...
            [first+(0:n-1); reshape(y, 2, n)])];
end
end
