function check_receiver_pris(status, logText, nExpected)
%CHECK_RECEIVER_PRIS  Require a successful C receiver run with every scheduled PRI.
if status ~= 0
    error('radar_receiver exited with status %d. Receiver log:\n%s', status, logText);
end
counts = regexp(logText, 'PRIs processed: (\d+)[^\r\n]*incomplete PRIs (\d+)', 'tokens', 'once');
if isempty(counts)
    error('Missing radar_receiver PRI summary. Expected %d PRIs. Receiver log:\n%s', nExpected, logText);
end
% The receiver reports skipped updates and queue drops together on overload.
% Other messages (e.g. serial output) can also contain the word "dropped".
lost = ~isempty(regexp(logText, 'PRIs ignored: [1-9]\d*|[1-9]\d* (PRIs dropped|CPI updates skipped)', 'once'));
if str2double(counts{1}) ~= nExpected || str2double(counts{2}) ~= 0 || lost
    error(['Expected %d complete PRIs with none ignored or dropped and no skipped CPI updates. ' ...
           'Processed %s, incomplete %s. Receiver log:\n%s'], nExpected, counts{1}, counts{2}, logText);
end
end
