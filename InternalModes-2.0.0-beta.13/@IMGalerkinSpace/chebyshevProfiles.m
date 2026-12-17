function profiles = chebyshevProfiles(grid,degree)
% The vertex hats sum to one. Replace the bottom hat by that sum to
% put the constant first without adding a dependent column.
if isa(grid,"IMCompositeVerticalGrid")
    elements = grid.elements;
    elementRows = grid.elementRows;
else
    elements = grid;
    elementRows = {1:grid.nPoints};
end
profiles = zeros(grid.nPoints,1+sum(degree));
profiles(:,1) = 1;
column = numel(elements)+1;
for e = 1:numel(elements)
    rows = elementRows{e};
    s = elements(e).calculus.nativeCoordinate;
    x = 2*(s-s(1))/(s(end)-s(1))-1;
    x([1 end]) = [-1;1];

    % Adjacent elements use the same column for their shared vertex.
    if e > 1
        profiles(rows,e) = (1-x)/2;
    end
    profiles(rows,e+1) = (1+x)/2;

    % T_j - T_{j-2} vanishes at both vertices, so these columns are local.
    previous = ones(size(x));
    current = x;
    for j = 2:degree(e)
        next = 2*x.*current-previous;
        column = column+1;
        profiles(rows,column) = next-previous;
        previous = current;
        current = next;
    end
end
end
