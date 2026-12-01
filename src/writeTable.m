function writeTable(file, header, rows)
% WRITETABLE  Write a CSV from a header cell array and a cell array of rows (numbers or strings).
fid = fopen(file, 'w');
fprintf(fid, '%s\n', strjoin(header, ','));
for i = 1:size(rows, 1)
    parts = cell(1, size(rows, 2));
    for j = 1:size(rows, 2)
        v = rows{i, j};
        if ischar(v), parts{j} = v; else parts{j} = sprintf('%.6g', v); end
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
fclose(fid);
end
