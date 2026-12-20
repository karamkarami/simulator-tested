function liveText = wait_for_receiver(doneFile, liveLog, timeoutSeconds)
%WAIT_FOR_RECEIVER  Check the background C receiver's exit status and read its log.
%   Live processing may fall behind. The recording is checked separately on replay.
t = tic;
while true
    if exist(doneFile, 'file')
        status = strtrim(fileread(doneFile));
        if ~isempty(status), break; end     % echo may have just opened the file
    end
    if toc(t) >= timeoutSeconds
        error('No receiver exit status in %s after %g s. See %s.', doneFile, timeoutSeconds, liveLog);
    end
    pause(1);
end
if ~exist(liveLog, 'file')
    error('Missing receiver log %s. Exit status in %s was "%s".', liveLog, doneFile, status);
end
liveText = fileread(liveLog);
if ~strcmp(status, '0')
    error('Live radar_receiver exit status "%s" in %s. Receiver log:\n%s', status, doneFile, liveText);
end
if isempty(regexp(liveText, 'PRIs processed: \d+', 'once'))
    error('Missing live radar_receiver PRI summary in %s. Receiver log:\n%s', liveLog, liveText);
end
end
