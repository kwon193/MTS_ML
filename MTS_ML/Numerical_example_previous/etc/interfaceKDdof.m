function [MnI, DnI, KnI, doffreenI, dofspecnI, doffree_I_nI, doffree_nI] = interfaceKDdof(Nel, elems, nodes, Inodes, M, D, K, doffree, dofspec)
% Obtain quantities near interface
% Output:
%   node_nI: node near interface
%   MnI, DnI, KnI: effective mass, damping, stiffness for node_nI (include free & spec)
%   doffreenI, dofspecnI: free and specified dofs for matrices (MnI, DnI, KnI)
%   dofInI: interface dofs for matrices (index for freedof in in  in freedof
%   nIdoffree: free dofs for node_nI

% tolerance
tol = 1e-7;
% node numbering on interface
node_num_I = zeros(0,1);
for iI = 1:size(Inodes,1)
    node_num_I = [node_num_I; find(abs(nodes(:,1)-Inodes(iI,1))<tol & abs(nodes(:,2)-Inodes(iI,2))<tol)];
end
% dof on interface
dof_I = unique([2*node_num_I-1; 2*node_num_I]);
% freedof on interface
temp = zeros(size(nodes,1)*size(nodes,2),1);
temp(dof_I) = 1;
temp(dofspec) = [];
doffree_I = find(temp==1);

% node numbering near interface
node_num_nI = zeros(0,1);
for iel = 1:Nel
    if any(find(elems(iel).conn==node_num_I))
        node_num_nI = [node_num_nI; full(elems(iel).conn)];
    end
end
node_num_nI = unique(node_num_nI);
% dof near interface
dof_nI = unique([2*node_num_nI-1; 2*node_num_nI]);
% freedof near interface
temp = zeros(size(nodes,1)*size(nodes,2),1);
temp(dof_nI) = 1;
temp(dofspec) = [];
doffree_nI = find(temp==1); 

% freedof for 'interface' in 'neaer interface'
doffree_I_nI = find(ismember(doffree_nI,doffree_I));

% Matrices
MnI = M(dof_nI,dof_nI);
DnI = D(dof_nI,dof_nI);
KnI = K(dof_nI,dof_nI);

% freedof, specdof in 'near interface'
dofspecnI = (1:length(dof_nI))';
doffreenI = find(ismember(dof_nI,doffree));
dofspecnI(doffreenI) = [];

end