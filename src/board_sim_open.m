function b = board_sim_open(cfg, sys, verbose)
%BOARD_SIM_OPEN  Start the simulated RDDC or TVR board on cfg.board.port (TCP).
%   MATLAB and Octave use Java NIO. board_sim_poll serves one connection
%   at a time without blocking the PRI loop. Writes update the simulated
%   registers, leaving the generated or recorded radar data unchanged.
%   Close with board_sim_close(b), including on Ctrl+C or errors.
if nargin < 3, verbose = true; end
b = [];
if ~isfield(cfg, 'board'), return; end
[b.regs, b.format] = board_registers(cfg, sys);
b.verbose = verbose;
b.nCommands = 0;
b.partial = '';
b.pending = [];
try
    % onCleanup captures the initial struct by value. Share the current
    % connection with that copy, including after any reconnects.
    b.client = javaObject('java.util.concurrent.atomic.AtomicReference');
    b.buf = javaMethod('allocate', 'java.nio.ByteBuffer', 64*16);
    b.obj = javaMethod('open', 'java.nio.channels.ServerSocketChannel');
    b.obj.configureBlocking(false);
    listener = b.obj.socket();
    listener.setReuseAddress(true);
    listener.bind(javaObject('java.net.InetSocketAddress', cfg.board.port));
    b.port = listener.getLocalPort();
catch err
    board_sim_close(b);
    warning('board_sim_open: cannot listen for board commands on TCP port %d: %s', cfg.board.port, err.message);
    b = [];
    return
end
if verbose
    fprintf('Board commands: listening on TCP port %d\n', b.port);
end
end
