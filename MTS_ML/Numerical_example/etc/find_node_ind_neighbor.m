function [node_ind_neighbor] = find_node_ind_neighbor(node_ind, Nel, elems)
% Find index of neighbor nodes
% INPUT:
%        node_ind: index of nodes
%        Nel: # of elements
%        elems: element information
% OUTPUT:
%        node_ind_neighbor: index of neighbor nodes (including node_ind)

node_ind_neighbor = zeros(0,1);
for iel = 1:Nel
    if any(find(elems(iel).conn==node_ind))
        node_ind_neighbor = [node_ind_neighbor; full(elems(iel).conn)];
    end
end
node_ind_neighbor = unique(node_ind_neighbor);

end