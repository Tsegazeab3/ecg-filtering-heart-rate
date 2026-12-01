function say(varargin)
% SAY  printf to console and append to the results summary log.
%   say('init', logfile) sets/clears the log file; say(fmt, args...) prints.
persistent logfile
if nargin == 2 && ischar(varargin{1}) && strcmp(varargin{1}, 'init')
    logfile = varargin{2}; fid = fopen(logfile, 'w'); if fid > 0, fclose(fid); end
    return
end
s = sprintf(varargin{:});
fprintf('%s', s);
if ~isempty(logfile)
    fid = fopen(logfile, 'a'); if fid > 0, fprintf(fid, '%s', s); fclose(fid); end
end
end
