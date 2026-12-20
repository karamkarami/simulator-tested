function ok = test_board()
%TEST_BOARD  TVR control register limits, command echo and reply to the UDP sender.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'src'));
cfg.board.port = 50125;
cfg.board.replyPort = 5100;  % client below uses a different source port
sys.vbdr = struct('mode', 1, 'codeIndex', 3, 'rfIndex', 25, 'prtIndex', 2, 'operationMode', 0);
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
rx = udp_receiver_open(50126, 2);
tx = struct('obj', rx.obj, 'kind', 'udpport', 'host', '127.0.0.1', 'port', cfg.board.port);
if strcmp(rx.kind, 'java')
    tx.kind = 'java';
    tx.addr = javaMethod('getByName', 'java.net.InetAddress', tx.host);
end
closer = onCleanup(@() udp_sender_close(tx)); %#ok<NASGU>
udp_send_datagram(tx, uint8('CNTL R 0x00 0x00'));
t0 = tic;
while b.nCommands == 0 && toc(t0) < 2
    b = board_sim_poll(b);
    pause(0.01);
end
assert(b.nCommands == 1);
switch rx.kind
    case 'java'
        dp = javaObject('java.net.DatagramPacket', zeros(1, 2048, 'int8'), 2048);
        rx.obj.receive(dp);
        data = typecast(int8(dp.getData()), 'uint8');
        pkt = data(1:dp.getLength());
    case 'matlab'
        dg = read(rx.obj, 1, 'uint8');
        pkt = uint8(dg.Data);
    otherwise
        pkt = uint8(read(rx.obj, rx.obj.NumBytesAvailable, 'uint8'));
end
assert(strcmp(char(pkt(:).'), 'CNTL R 0x00 0x00 Returned Value = 0x00000001'));
ok = true;
fprintf('TVR board commands: PASS\n');
end
