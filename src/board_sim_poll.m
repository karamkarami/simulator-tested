function b = board_sim_poll(b)
%BOARD_SIM_POLL  Serve up to 64 fixed-width board commands without waiting.
%   One read of at most 1024 bytes plus at most 15 buffered bytes. A
%   partial TCP write must finish before reading any more commands.
if isempty(b) || ~b.obj.isOpen(), return; end
ch = b.client.get();
try
    if isempty(ch) || ~ch.isOpen()
        ch = b.obj.accept();
        if isempty(ch), return; end
        b.client.set(ch);
        ch.configureBlocking(false);
        socket = ch.socket();
        socket.setTcpNoDelay(true);
        b.partial = '';
        b.pending = [];
    end
    if ~isempty(b.pending)
        ch.write(b.pending);
        if b.pending.hasRemaining(), return; end
        b.pending = [];
    end
    b.buf.clear();
    n = ch.read(b.buf);
catch err
    b = disconnect(b, ch, err.message);
    return
end
if n < 0
    b = disconnect(b, ch, '');
    return
end
if n == 0, return; end
arr = b.buf.array();
raw = typecast(int8(arr(1:n)), 'uint8');
% Non-printing bytes, including CR/LF/NUL separators, cannot be part of a
% command. Keep their place so malformed bytes never join two fragments.
raw(raw < 32 | raw > 126) = uint8('?');
stream = [b.partial, char(raw(:).')];
starts = regexp(stream, 'CNTL [WRwr] 0[xX][0-9A-Fa-f]{2} 0[xX][0-9A-Fa-f]{2}', 'start');
replies = cell(1, numel(starts));
for j = 1:numel(starts)
    line = stream(starts(j):starts(j)+15);
    [replies{j}, b.regs, info] = board_command(line, b.regs, b.format);
    b.nCommands = b.nCommands + 1;
    if b.verbose, fprintf('board command: %s\n', info); end
end
if ~isempty(starts), stream = stream(starts(end)+16:end); end
b.partial = stream(max(1, end-14):end);
reply = [replies{:}];
if isempty(reply), return; end
b.pending = javaMethod('wrap', 'java.nio.ByteBuffer', typecast(uint8(reply), 'int8'));
try
    ch.write(b.pending);
    if ~b.pending.hasRemaining(), b.pending = []; end
catch err
    b = disconnect(b, ch, err.message);
end
end

function b = disconnect(b, ch, message)
if b.verbose && ~isempty(message), fprintf('Board TCP connection: %s\n', message); end
if ~isempty(ch)
    try
        ch.close();
    catch
    end
end
b.partial = '';
b.pending = [];
end
