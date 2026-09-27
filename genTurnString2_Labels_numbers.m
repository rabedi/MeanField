function [labels, numbers] = genTurnString2_Labels_numbers(line)
if nargin < 1
    line = 'eEnu 5.0			5.0	Td3D	1e-12';
    line = '5.0			5.0	Td3D	1e-12';
end

tokens = regexp(line, '[,\t ]+', 'split');
nums = [];
labels = cell(0);
numbers = cell(0);
val = str2double(tokens{1});
if (~isnan(val))
    labels{end+1} = 'gen';
end

for i = 1:numel(tokens)
    str = tokens{i};
    if ((isempty(str)) || (str(1) == ' '))
        continue;
    end
    val = str2double(str);
    if isnan(val)
        labels{end+1} = tokens{i};
        if (~isempty(nums))
            numbers{end+1} = nums;
        end
        nums = [];
    else
        nums(end+1) = val;
    end
end
if (~isempty(nums))
    numbers{end+1} = nums;
end

