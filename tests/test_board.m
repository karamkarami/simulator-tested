function ok = test_board()
%TEST_BOARD  RDDC and TVR control register limits and fixed-width TCP exchanges.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));
cfg.board.port = 0;    % let the OS choose a free TCP port
sys.vbdr = struct('format', 'vbdr', 'mode', 1, 'codeIndex', 3, 'rfIndex', 25, 'prtIndex', 2, 'operationMode', 0);
regs = board_registers(cfg, sys);
assert(isequal(regs([1 2 3 6 41]).', [1 3 25 2 0]) && nnz(regs) == 4);
[r, regs] = board_command('CNTL W 0x02 0x1C', regs);
assert(strcmp(r, 'CNTL W 0x02 0x1C Returned Value = 0x00000000') && regs(3) == 28);
r = board_command('CNTL R 0x02 0x00', regs);
assert(strcmp(r, 'CNTL R 0x02 0x00 Returned Value = 0x0000001C'));
for addr = [0 1 2 5 40]
    [~, limit] = board_register_name(addr);
    for value = [limit 0]
        cmd = sprintf('CNTL W 0x%02X 0x%02X', addr, value);
        [r, regs] = board_command(cmd, regs);
        assert(strcmp(r, [cmd ' Returned Value = 0x00000000']) && regs(addr+1) == value);
    end
    [r, after] = board_command(sprintf('CNTL W 0x%02X 0x%02X', addr, limit+1), regs);
    assert(isempty(r) && isequal(after, regs));
end
for cmd = {'hello', 'CNTL R 0x01 0x01', 'CNTL W 0x03 0x01', 'CNTL W 0x29 0x02', 'CNTL W 0x02 0x100'}
    [r, after] = board_command(cmd{1}, regs);
    assert(isempty(r) && isequal(after, regs));
end

b = board_sim_open(cfg, sys, false);
assert(~isempty(b), 'Could not open the simulated TVR board');
closeBoard = onCleanup(@() board_sim_close(b)); %#ok<NASGU>
b = board_sim_poll(b);                           % no connection: must not block
assert(b.nCommands == 0);
addr = javaObject('java.net.InetSocketAddress', '127.0.0.1', b.port);
client = connect_client(addr);
closeClient = onCleanup(@() client.close());
cmd = 'CNTL W 0x02 0x1C';
query = 'CNTL R 0x02 0x00';
written = [cmd ' Returned Value = 0x00000000'];
readback = [query ' Returned Value = 0x0000001C'];
assert(numel(cmd) == 16 && numel(written) == 44);

% Send just the first bytes. The next poll must return while waiting for
% the rest of the command, with the original register unchanged.
send_text(client, cmd(1:7));
b = await_fragment(b, cmd(1:7));
assert(b.nCommands == 0 && b.regs(3) == 25);
send_text(client, [cmd(8:end), query, char([13 10 0]), query]);
b = check_reply(b, client, [written readback readback]);
assert(b.nCommands == 3 && b.regs(3) == 28);

% Invalid commands get no reply or register update. The reader resyncs
% even after arbitrary bytes and a malformed command.
send_text(client, ['bad', char(0), 'CNTL W 0x02 0xFF', 'CNTL W 0x02 0xG0', ...
                   'CNTL W 0x02 0x1 ', 'CNTL W 0x2  0x01', query]);
b = check_reply(b, client, readback);
assert(b.regs(3) == 28);

% A burst bigger than the per-poll budget must be processed in order.
before = b.nCommands;
send_text(client, repmat(query, 1, 70));
b = check_reply(b, client, repmat(readback, 1, 70));
assert(b.nCommands == before + 70);

% Drop the connection halfway through a write. Neither that prefix nor
% any replies may carry over to the next client. Registers must persist.
send_text(client, cmd(1:11));
b = await_fragment(b, cmd(1:11));
clear closeClient
second = connect_client(addr);
closeSecond = onCleanup(@() second.close()); %#ok<NASGU>
send_text(second, [' 0x2A', query]);
b = check_reply(b, second, readback);
assert(b.regs(3) == 28);
active = b.client.get();
assert(active.isOpen());
clear closeBoard                                  % cleanup captured the initial b
assert(~active.isOpen() && ~b.obj.isOpen());
board_sim_close(b);                              % idempotent
check_rddc();
ok = true;
fprintf('RDDC and TVR board commands over TCP: PASS\n');
end

function check_rddc()
cfg = radar_config();
cfg.modes.active = 0;
cfg = apply_radar_mode(cfg);
cfg.udp.format = 'rddc';
cfg.board.port = 0;
cfg.board.operationMode = 4;
cfg.board.stc = [4 3 2 1];
cfg.board.gain = [2 3 4 1];
cfg.ant.rpm = 12;
cfg.wave.short.fc_Hz = 165e6;
cfg.wave.long.fc_Hz = 178e6;
cfg.wave.short.codeIndex = 4;
cfg.wave.long.codeIndex = 2;
cfg.prf.mode = 'staggered';
cfg.prf.staggerSet = 3;
cfg.clutter.enable = false;
cfg.console.enable = false;
sys = setup_radar(cfg);
regs = board_registers(cfg, sys);
assert(isequal(regs([1 2 3 4 6 41:51]).', [0 4 15 28 3 4 4 3 2 1 2 3 4 1 0 12]));
assert(isequal(regs, board_registers(cfg, [])));    % replay uses the same defaults
for cmd = {'CNTL R 0x03 0x01', 'CNTL W 0x3 0x02', 'CNTL W 0x03 0x2', 'CNTL W 0x03 0x02 '}
    [r, after] = board_command(cmd{1}, regs, 'rddc');
    assert(isempty(r) && isequal(after, regs));
end

b = board_sim_open(cfg, sys, false);
assert(~isempty(b), 'Could not open the simulated RDDC board');
closeBoard = onCleanup(@() board_sim_close(b)); %#ok<NASGU>
addr = javaObject('java.net.InetSocketAddress', '127.0.0.1', b.port);
client = connect_client(addr);
closeClient = onCleanup(@() client.close());
query = 'CNTL R 0x03 0x00';
cmd = 'CNTL W 0x03 0xFF';
readback = [query ' Returned Value = 0x000000FF'];
send_text(client, query(1:5));
b = await_fragment(b, query(1:5));
send_text(client, [query(6:end), cmd, query, 'CNTL R 0x03 0x01', ...
                   'CNTL W 0xFF 0xFE', 'CNTL R 0xFF 0x00']);
b = check_reply(b, client, [query ' Returned Value = 0x0000001C', ...
                            cmd ' Returned Value = 0x00000000', readback, ...
                            'CNTL W 0xFF 0xFE Returned Value = 0x00000000', ...
                            'CNTL R 0xFF 0x00 Returned Value = 0x000000FE']);
assert(b.regs(4) == 255 && b.regs(256) == 254 && b.regs(3) == 15);
clear closeClient
second = connect_client(addr);
closeSecond = onCleanup(@() second.close()); %#ok<NASGU>
send_text(second, query);
b = check_reply(b, second, readback);
assert(b.regs(4) == 255);

% Empty selections default to the first option of the configured mode.
cfg.wave.short.codeIndex = [];
cfg.prf.staggerSet = [];
cfg.ant.rpm = [];
regs = board_registers(cfg, []);
assert(isequal(regs([2 6 51]).', [1 1 6]));

% Mode 1 disables F1 and uses LFM and a fixed PRF.
cfg.modes.active = 1;
cfg = apply_radar_mode(cfg);
cfg.wave.long.fc_Hz = 182e6;
regs = board_registers(cfg, []);
assert(isequal(regs([1 2 3 4 6]).', [1 0 0 32 0]));
end

function ch = connect_client(addr)
ch = javaMethod('open', 'java.nio.channels.SocketChannel', addr);
ch.configureBlocking(false);
end

function send_text(ch, text)
buf = javaMethod('wrap', 'java.nio.ByteBuffer', typecast(uint8(text), 'int8'));
t0 = tic;
while buf.hasRemaining() && toc(t0) < 3
    if ch.write(buf) == 0, pause(0.001); end
end
assert(~buf.hasRemaining(), 'TCP test client did not send its command');
end

function b = await_fragment(b, expected)
t0 = tic;
while ~strcmp(b.partial, expected) && toc(t0) < 3
    b = board_sim_poll(b);
    pause(0.001);
end
assert(strcmp(b.partial, expected), 'TCP server did not buffer the command fragment');
end

function b = check_reply(b, client, expected)
buf = javaMethod('allocate', 'java.nio.ByteBuffer', numel(expected)+1);
t0 = tic;
while buf.position() < numel(expected) && toc(t0) < 3
    before = b.nCommands;
    b = board_sim_poll(b);
    assert(b.nCommands - before <= 64);
    n = client.read(buf);
    assert(n >= 0, 'TCP server closed the connection before replying');
    if n == 0, pause(0.001); end
end
bytes = buf.array();
assert(buf.position() == numel(expected), 'Unexpected length of TCP reply');
bytes = bytes(1:numel(expected));
assert(isequal(char(bytes(:).'), expected));
end
