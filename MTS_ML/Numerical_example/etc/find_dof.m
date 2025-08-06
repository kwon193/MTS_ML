function [dof_node] = find_dof(node_ind, Nnodes, dim, dofspec)
% Find dof corresponding to node number
% Nnodes: number of nodes
% dim: dimension (1, 2, 3)
% dofspec: specified nodes in all dof set

% INPUT:
%        node_ind: index of nodes
%        Nnodes: # of nodes
%        dim: dimension (1,2,3)
%        dofspec: dof of specified nodes within total dof
% OUTPUT:
%        dof_node: dof of nodes


if dim == 1
    dof_node = node_ind;
elseif dim ==2
    dof_node = unique([2*node_ind-1; 2*node_ind]);
elseif dim ==3
    dof_node = unique([3*node_ind-2; 3*node_ind-1; 3*node_ind]);
end
temp = zeros(Nnodes*dim,1); temp(dof_node) = 1; temp(dofspec) = [];
dof_node = find(temp==1);

end