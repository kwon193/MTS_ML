function [dof_I,dof_nI,dof_nnI,dof_I_nI,dof_nI_nnI] = dof_I_nI_nnI(Inodes, Nnodes, nodes, Nel, elems, dim, dofspec)
% Obtain quantities near interface
% INPUT:
%        Inodes: nodes on interface
%        Nnodes: # of nodes
%        nodes: nodes in domain
%        Nel: # of elements
%        elems: element information
%        dim: dimension (1,2,3)
%        dofspec: dof of specified nodes within total dof
% OUTPUT:
%        dof_I: dof of nodes on interface
%        dof_nI: dof of nodes in neighbor interface (including dof_I)
%        dof_nnI: dof of nodes in neighbor neighbor interface (including dof_nI)
%        dof_I_nI: dof of nodes on interface within dof of nodes in neighbor interface
%        dof_nI_nnI: dof of nodes in neighbor interface within dof of nodes in neighbor neighbor interface

% tolerance
tol = 1e-7;

% node index on interface
node_ind_I = zeros(size(Inodes,1),1);
for iI = 1:size(Inodes,1)
    node_ind_I(iI) = find(abs(nodes(:,1)-Inodes(iI,1))<tol & abs(nodes(:,2)-Inodes(iI,2))<tol);
end

% dof on I (interface)
[dof_I] = find_dof(node_ind_I, Nnodes, dim, dofspec);

% node index & dof of nodes in nI (neighbor I)
[node_ind_nI] = find_node_ind_neighbor(node_ind_I, Nel, elems);
[dof_nI] = find_dof(node_ind_nI, Nnodes, dim, dofspec);

% node index & dof of nodes in nnI (neighbor nI)
[node_ind_nnI] = find_node_ind_neighbor(node_ind_nI, Nel, elems);
[dof_nnI] = find_dof(node_ind_nnI, Nnodes, dim, dofspec);

% dof of nodes on I within dof of nodes in nI
[~,dof_I_nI] = ismember(dof_I,dof_nI);

% dof of nodes in nI within dof of nodes in nnI
[~,dof_nI_nnI] = ismember(dof_nI,dof_nnI);

end