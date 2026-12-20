function board_sim_close(b)
%BOARD_SIM_CLOSE  Close the listener and current TVR client, even if the
%   caller holds the struct returned before the client was accepted.
if isempty(b), return; end
if isfield(b, 'obj')
    try
        b.obj.close();
    catch
    end
end
if isfield(b, 'client')
    try
        ch = b.client.get();
        if ~isempty(ch), ch.close(); end
    catch
    end
end
end
