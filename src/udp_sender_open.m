function u = udp_sender_open(cfgUdp, vbdr)
%UDP_SENDER_OPEN  Open a UDP sender for streaming the DDC output.
%   u = UDP_SENDER_OPEN(cfg.udp) sends in the format cfg.udp.format ('rddc' when missing);
%   u = UDP_SENDER_OPEN(cfg.udp, sys.vbdr) opens the TVR sender when the
%   format is 'vbdr'. cfg.udp.vbdr.port overrides the general data port.
%   Uses udpport (MATLAB R2020b+, or the Octave instrument-control package)
%   and falls back to a Java DatagramSocket.
u = cfgUdp;
if ~isfield(u, 'format') || isempty(u.format), u.format = 'rddc'; end
u.format = lower(u.format);
if strcmp(u.format, 'vbdr')
    if nargin < 2 || isempty(vbdr)
        error('udp_sender_open: the format ''vbdr'' needs the layout of the stream (sys.vbdr of setup_radar.m).');
    end
    if isfield(u, 'vbdr') && isfield(u.vbdr, 'port') && ~isempty(u.vbdr.port)
        u.port = u.vbdr.port;
    end
    u.vbdr = vbdr;
    % A recording can change modes. MATLAB must never split the larger
    % IQ packet when the first frame happens to be the shorter dual mode.
    modes = [udp_vbdr_layout(0), udp_vbdr_layout(1)];
    datagramSize = max([modes.packetBytes]);
else
    datagramSize = 64 + u.payloadBytes;              % header + payload of one datagram
end
u.loss = 0;
try
    u.obj  = udpport('datagram');                    % MATLAB
    % every write must go out as ONE datagram (MATLAB's default limit is 512 bytes)
    u.obj.OutputDatagramSize = datagramSize;
    u.kind = 'udpport';
catch
    try
        pkg('load', 'instrument-control');           % Octave
        u.obj  = udpport();
        u.kind = 'udpport';
    catch
        u.obj  = javaObject('java.net.DatagramSocket');
        u.addr = javaMethod('getByName', 'java.net.InetAddress', u.host);
        % Keep packet construction outside the timed send loop. The buffer
        % and its length are replaced together for every IQ or IF packet.
        u.datagram = javaObject('java.net.DatagramPacket', zeros(1, datagramSize, 'int8'), 0, u.addr, u.port);
        u.kind = 'java';
    end
end
end
