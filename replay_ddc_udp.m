function stats = replay_ddc_udp(folder, varargin)
%REPLAY_DDC_UDP  Send recorded DDC output files over UDP with the original PRI timing.
%
%   REPLAY_DDC_UDP() sends the files ddc_<n>.mat of cfg.io.ddcFolder (written
%   by run_radar_sim with cfg.io.saveDdc = true) to the UDP destination
%   of the selected format in radar_config.m.
%   REPLAY_DDC_UDP(folder, name, value, ...) sends the files of another folder
%   and/or changes options:
%     'host', 'port'   destination (cfg.udp.host, cfg.udp.port for RDDC
%                       or cfg.udp.vbdr.port for TVR)
%     'payloadBytes'    DDC bytes per RDDC datagram (cfg.udp.payloadBytes)
%     'format'   cfg.udp.format  'rddc' or 'vbdr'. TVR sends element 1 and
%                       hdr.spectrum in separate datagrams. IQ-only files
%                       use zeros for the missing IF signal. Each record
%                       selects mode 0 or 1 by the number of I/Q samples.
%     'board'    true   answer RDDC or TVR commands on cfg.board.port (TCP)
%                       RDDC starts with the active radar_config mode's registers
%     'speed'    1      replay speed (2 = twice as fast, 0.5 = half as fast)
%     'spread'   0      the datagrams of a PRI are sent evenly over this fraction
%                       of the PRI (0 = all at the PRI start, as the simulator does;
%                       e.g. 0.8 gives a smooth data rate for small receive buffers)
%     'keepGaps' true   a skipped sector (gap in the pulse numbers) keeps its real
%                       duration; false = the next PRI follows after one PRI
%     'catchUp'  false  after a PRI that went out late, the following PRIs keep the
%                       PRI spacing (the replay gets longer); true = they are sent
%                       at once until the original schedule is reached again
%     'preloadMB' 2048  files read and split into datagrams before sending starts,
%                       up to this total file size [MB] (inf = all files); the
%                       others are read in the idle time between PRIs and datagrams
%     'verbose'  true
%   stats = REPLAY_DDC_UDP(...) returns the number of PRIs, datagrams and
%   bytes, the run time and the timing: stats.sent_s is the time each PRI went
%   out (relative to the first one), stats.late_s its delay against its schedule.
%
%   Nothing is processed: the stored int16 I/Q samples and header go out in
%   exactly the same datagrams as the live stream of run_radar_sim
%   (udp_make_packets.m, header format in README.md), so the receiver sees
%   no difference between a replay and the simulator.
%
%   Timing: the send time of every PRI comes from the PRI start times in the
%   file headers, on one clock (no accumulated drift). The loop sleeps until
%   20 ms before a send time and then busy-waits, so a PRI leaves within a few
%   microseconds of its time when the computer is fast enough. Reading the
%   files never delays a PRI: it is done only while the next datagram is not
%   yet due. Keep in mind:
%   * RDDC with 48 elements in mode 0 sends about 348 kB of I/Q per PRI,
%     about 2.35 Gbit/s. Use localhost or 10 Gbit Ethernet and consider
%     'payloadBytes' 65400 to send only six datagrams per PRI.
%   * TVR datagrams are fixed in size. The network must support IP
%     fragmentation or a sufficiently large MTU (up to 8656 UDP payload bytes).
%   * Reading a file can take longer than one PRI; preload the files
%     ('preloadMB') when the idle time is too short to read them.
%   stats.late_s shows whether the timing was kept. For exact real-time
%   timing use the C sender, which reads the same files and sends the same
%   datagrams: radar_receiver_<os>/build/radar_stream_send <folder> (see
%   radar_receiver_<os>/README.md).
%
%   Example:
%     cfg = radar_config;  cfg.io.saveDdc = true;  cfg.io.saveRaw = false;
%     cfg.sim.sectors_deg = [20 45];
%     run_radar_sim(cfg);                          % records output/ddc_pulses/ddc_<n>.mat
%     stats = replay_ddc_udp([], 'host', '192.168.1.20', 'port', 50000);

root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'src'));
cfg = radar_config();
if nargin < 1 || isempty(folder), folder = cfg.io.ddcFolder; end
opt = struct('host', cfg.udp.host, 'port', [], 'payloadBytes', cfg.udp.payloadBytes, ...
             'format', cfg.udp.format, 'board', true, ...
             'speed', 1, 'spread', 0, 'keepGaps', true, 'catchUp', false, 'preloadMB', 2048, 'verbose', true);
for i = 1:2:numel(varargin)
    if ~isfield(opt, varargin{i}), error('replay_ddc_udp: unknown option ''%s''', varargin{i}); end
    opt.(varargin{i}) = varargin{i+1};
end
spin_s    = 20e-3;                                   % busy-wait before every send time (pause() can
                                                     % wake up late, on Windows by several ms) [s]
lateTol_s = 1e-4;                                    % a PRI sent later than this counts as late

files = dir(fullfile(folder, 'ddc_*.mat'));
if isempty(files), error('replay_ddc_udp: no ddc_*.mat files in %s', folder); end
[names, order] = sort({files.name});                 % zero-padded pulse numbers: file order = pulse order
names = cellfun(@(n) fullfile(folder, n), names, 'UniformOutput', false);
fileMB = cumsum([files(order).bytes]) / 2^20;
nPri = numel(names);

opt.format = lower(char(opt.format));                % normalize MATLAB string scalars for board setup
if ~any(strcmp(opt.format, {'rddc', 'vbdr'})), error('replay_ddc_udp: ''format'' must be ''rddc'' or ''vbdr'''); end
vbdr = [];
modes = [];
if strcmp(opt.format, 'vbdr')
    if isempty(opt.port), opt.port = cfg.udp.vbdr.port; end
    % Only the initial board registers use the first recording. Each file
    % selects its own TVR layout and register values in prepare_pri.
    first = load(names{1}, 'I', 'hdr');
    modes = [udp_vbdr_layout(0), udp_vbdr_layout(1)];
    vbdr = recorded_settings(modes, first);
    vbdr.operationMode = cfg.board.operationMode;
    if opt.verbose && (~isfield(first.hdr, 'spectrum') || isempty(first.hdr.spectrum))
        fprintf('TVR: no IF samples in the first recording. Missing spectra will be sent as zeros.\n');
    end
    clear first
elseif isempty(opt.port)
    opt.port = cfg.udp.port;
end
u = udp_sender_open(struct('host', opt.host, 'port', opt.port, 'payloadBytes', opt.payloadBytes, ...
                           'format', opt.format), vbdr);
closer = onCleanup(@() udp_sender_close(u));         % also on Ctrl+C or error
board = [];
if opt.board
    cfg.udp.format = opt.format;
    sys = [];                                        % RDDC uses radar_config defaults
    if ~isempty(vbdr), sys = struct('vbdr', vbdr); end
    board = board_sim_open(cfg, sys, opt.verbose);
    closeBoard = onCleanup(@() board_sim_close(board)); %#ok<NASGU>
end

% Read and split the first PRIs before the clock starts
pri = cell(1, nPri);
nReady = max(1, sum(fileMB <= opt.preloadMB));
prepTime = 0;                                        % (pessimistic) time to prepare one PRI [s]
for k = 1:nReady
    t1 = tic;
    pri{k} = prepare_pri(names{k}, opt.payloadBytes, modes);
    prepTime = max(prepTime, toc(t1));
    if ~isempty(board), board = board_sim_poll(board); end
end
if opt.verbose
    fprintf('Replaying %d PRIs from %s to %s:%d (speed %g, %d preloaded)\n', nPri, folder, opt.host, ...
            opt.port, opt.speed, nReady);
end

late = zeros(1, nPri);                               % delay of every PRI against its schedule [s]
sent = zeros(1, nPri);                               % time the first datagram of every PRI went out [s]
nDatagrams = 0;
nBytes = 0;
nRead = 0;                                           % PRIs that had to be read when they were due
clk = tic;
tStart = toc(clk) + 0.01;                            % send time of the first PRI
tNextPrint = 5;
nextPoll = 0;
prev = [];
for k = 1:nPri
    if k > nReady                                    % not prepared in time: read it now
        pri{k} = prepare_pri(names{k}, opt.payloadBytes, modes);
        nReady = k;
        nRead = nRead + 1;
    end
    p = pri{k};
    pri{k} = [];                                     % free the memory
    if isempty(prev)
        tPri = tStart;
    else
        dt = p.time_s - prev.time_s;
        if ~opt.keepGaps && p.pulseNumber ~= prev.pulseNumber + 1
            dt = prev.pri_s;                         % skipped sector -> one PRI
        end
        tPri = tPri + dt/opt.speed;
    end
    prev = p;
    nPkt = numel(p.packets);
    dtPkt = opt.spread * p.pri_s / opt.speed / nPkt; % spacing of the datagrams of this PRI

    for j = 1:nPkt
        % A burst has one deadline. Avoid repeating wait and control work
        % for every fragment of an RDDC pulse with zero packet spacing.
        if j == 1 || dtPkt > 0
            tSend = tPri + (j-1)*dtPkt;
            % use the time until tSend to read the next files
            while nReady < nPri && tSend - toc(clk) > prepTime + 1e-3
                t1 = toc(clk);
                pri{nReady+1} = prepare_pri(names{nReady+1}, opt.payloadBytes, modes);
                nReady = nReady + 1;
                prepTime = max(0.95*prepTime, toc(clk) - t1);
                if ~isempty(board), board = board_sim_poll(board); end
            end
            % Java NIO polling on every PRI can consume the time needed
            % for a UDP burst. Check at 10 ms intervals and in long waits.
            if ~isempty(board) && toc(clk) >= nextPoll
                board = board_sim_poll(board);
                nextPoll = toc(clk) + 0.01;
            end
            board = wait_until(clk, tSend, spin_s, board);
        end
        if j == 1
            sent(k) = toc(clk);
            late(k) = sent(k) - tPri;
            if ~opt.catchUp && late(k) > lateTol_s
                tPri = tPri + late(k);               % keep the PRI spacing from here on
            end
        end
        udp_send_datagram(u, p.packets{j});
        nBytes = nBytes + numel(p.packets{j});
    end
    nDatagrams = nDatagrams + nPkt;

    if opt.verbose && toc(clk) > tNextPrint
        fprintf('  PRI %d of %d (pulse %d), max delay so far %.3f ms\n', k, nPri, p.pulseNumber, 1e3*max(late(1:k)));
        tNextPrint = tNextPrint + 5;
    end
end
runTime = toc(clk) - tStart;
if ~isempty(board), board_sim_poll(board); end
clear closer                                         % closes the socket

stats.nPri        = nPri;
stats.nDatagrams  = nDatagrams;
stats.nBytes      = nBytes;
stats.runTime_s   = runTime;
stats.late_s      = late;
stats.sent_s      = sent - sent(1);
stats.maxLate_s   = max(late);
stats.nLate       = sum(late > lateTol_s);
stats.nReadLate   = nRead;
if opt.verbose
    fprintf(['Sent %d PRIs (%d datagrams, %.1f MB) in %.2f s: %d PRIs more than 0.1 ms late, ', ...
             'max delay %.3f ms, median %.1f us\n'], nPri, nDatagrams, nBytes/2^20, runTime, stats.nLate, ...
            1e3*stats.maxLate_s, 1e6*median(late));
    if stats.nLate > 0
        fprintf('  To keep the PRI timing: use a larger ''preloadMB'' or a lower ''speed''.\n');
    end
end
end

function p = prepare_pri(fileName, payloadBytes, modes)
% Read one DDC file and split it into the datagrams of the live stream.
s = load(fileName);
vbdr = [];
if ~isempty(modes), vbdr = recorded_settings(modes, s); end
p.packets     = udp_make_packets(s.hdr, s.I, s.Q, payloadBytes, vbdr);
p.time_s      = s.hdr.time_s;
p.pri_s       = s.hdr.pri_s;
p.pulseNumber = s.hdr.pulseNumber;
end

function v = recorded_settings(modes, s)
% Infer the layout before checking its timing and optional IF data.
v = modes([modes.nDdc] == size(s.I, 1));
if isempty(v)
    error('replay_ddc_udp: TVR needs %d or %d I/Q samples per frame.', modes(1).nDdc, modes(2).nDdc);
end
v.format = 'vbdr';
hdr = s.hdr;
% Reject invalid scheduling fields before an infinite send time can
% reach wait_until. The previous PRT can be zero, the current PRI cannot.
if ~isnumeric(hdr.time_s) || ~isscalar(hdr.time_s) || ~isreal(hdr.time_s) || ~isfinite(hdr.time_s) || ...
        ~isnumeric(hdr.pri_s) || ~isscalar(hdr.pri_s) || ~isreal(hdr.pri_s) || ~isfinite(hdr.pri_s) || hdr.pri_s <= 0
    error('replay_ddc_udp: TVR needs a finite start time and a positive finite PRI.');
end
% TVR register values in the recording. Defaults for older IQ-only files.
v.codeIndex = 0;
v.rfIndex = 25;
v.prtIndex = 0;
if isfield(hdr, 'codeIndex'), v.codeIndex = hdr.codeIndex; end
if isfield(hdr, 'prtIndex'), v.prtIndex = hdr.prtIndex; end
if isfield(hdr, 'rfIndex')
    v.rfIndex = hdr.rfIndex;
elseif isfield(hdr, 'longFc_Hz')
    v.rfIndex = hdr.longFc_Hz/1e6 - 150;
elseif isfield(hdr, 'fc_Hz')
    v.rfIndex = hdr.fc_Hz/1e6 - 150;
end
end

function board = wait_until(clk, t, spin_s, board)
% Wait until toc(clk) = t: sleep for the coarse part, busy-wait for the last spin_s.
dt = t - toc(clk);
% Service TCP during long sector gaps and slow playback. Keep the original
% send deadline and leave the final spin uninterrupted.
while ~isempty(board) && dt > spin_s + 0.02
    pause(0.02);
    board = board_sim_poll(board);
    dt = t - toc(clk);
end
if dt > spin_s
    pause(dt - spin_s);
end
while toc(clk) < t
end
end
