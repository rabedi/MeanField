function genPrintHeaderValues(values, header, fid, printHeader, preValStr, preHeader, delim)
if nargin < 4
    printHeader = 1;
end
if nargin < 5
    preValStr = cell(0);
end
if nargin < 6
    preHeader = cell(0);
end
if nargin < 7
    delim = ',';
end
sz_pre = length(preValStr);
sz_values = length(values);

if (printHeader)
    for i = 1:sz_pre
        fprintf(fid, '%s%s', preHeader{i}, delim);
    end
    for i = 1:sz_values
        fprintf(fid, '%s%s', header{i}, delim);
    end
    fprintf(fid, '\n');
end
for i = 1:sz_pre
    fprintf(fid, '%s%s', preValStr{i}, delim);
end
for i = 1:sz_values
    fprintf(fid, '%g%s', values(i), delim);
end
fprintf(fid, '\n');

