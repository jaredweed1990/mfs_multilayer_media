function totalMBytes = cellMBytes(C)
% Return the total number of Mbytes stored in the cell array <C>. This 
% function operates recursively if the cell contains cells itself.
    totalMBytes = 0;
    for k=1:numel(C)
        elem = C{k};
        if iscell(elem)
            totalMBytes = totalMBytes + cellMBytes(elem);
        else
            totalMBytes = totalMBytes + whos('elem').bytes/1024/1024;
        end
    end
end