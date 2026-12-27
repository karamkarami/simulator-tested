function [folder, maxPris] = udp_dump_folder(cfg)
%UDP_DUMP_FOLDER  Shared settings for UDP reception and C configuration export.
%   An empty folder means disabled. A missing limit means unlimited (-1).
folder = '';
maxPris = -1;
if ~isfield(cfg, 'udp') || ~isfield(cfg.udp, 'dump'), return; end
d = cfg.udp.dump;
if ~isstruct(d) || ~isscalar(d) || ~isfield(d, 'enable') || ...
        ~(islogical(d.enable) || isnumeric(d.enable)) || ~isscalar(d.enable) || ...
        ~isreal(d.enable) || ~(d.enable == 0 || d.enable == 1)
    error('cfg.udp.dump.enable must be true or false.');
end
if ~d.enable, return; end
if isfield(d, 'maxPris')
    n = d.maxPris;
    % The C configuration reader represents scalar false and true as 0 and 1.
    if islogical(n) && isscalar(n), n = double(n); end
    if ~isnumeric(n) || ~isscalar(n) || ~isreal(n) || ...
            ~isfinite(n) || n < -1 || double(n) > 2147483647 || n ~= fix(n)
        error('cfg.udp.dump.maxPris must be an integer from -1 to 2147483647.');
    end
    maxPris = double(n);
    if maxPris == 0, return; end
end
if isfield(d, 'folder')
    folder = d.folder;
    if isstring(folder) && isscalar(folder), folder = char(folder); end
end
if ~ischar(folder) || ~isrow(folder) || isempty(strtrim(folder)) || ...
        any(folder < 32 | folder == 127) || numel(unicode2native(folder, 'UTF-8')) > 1023
    error('cfg.udp.dump.folder must be a nonblank path without control characters (max 1023 UTF-8 bytes).');
end
end
