function rx = udp_receiver_open(port, timeout_s, cfg)
%UDP_RECEIVER_OPEN  Open a UDP receiver (used by udp_receive_pulse.m).
%   Uses udpport (MATLAB R2020b+, or the Octave instrument-control package)
%   and falls back to a Java DatagramSocket.
%   Pass cfg from radar_config() to override cfg.udp.format and cfg.udp.dump.
%   When enabled, rx.dump.folder holds the directory for this session.
%   cfg.udp.dump.maxPris limits text capture across all reads on this socket.
if nargin < 3
    cfg = struct();
    if exist('radar_config', 'file'), cfg = radar_config(); end
end
[folder, maxPris] = udp_dump_folder(cfg);
try
    rx.obj  = udpport('datagram', 'LocalPort', port, 'Timeout', timeout_s);   % MATLAB
    rx.kind = 'matlab';
catch
    try
        pkg('load', 'instrument-control');                                     % Octave
        rx.obj  = udpport('LocalPort', port, 'Timeout', timeout_s);
        rx.kind = 'octave';
    catch
        rx.obj  = javaObject('java.net.DatagramSocket', port);
        rx.obj.setSoTimeout(round(1000*timeout_s));
        rx.kind = 'java';
    end
end
rx.timeout_s = timeout_s;
rx.format = 'rddc';
if isfield(cfg, 'udp') && isfield(cfg.udp, 'format'), rx.format = cfg.udp.format; end
rx.dump = [];
if ~isempty(folder), rx.dump = UdpPriDump(folder, maxPris); end
end
