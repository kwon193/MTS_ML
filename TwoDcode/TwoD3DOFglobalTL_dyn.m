function [fint,D,K,fext] = TwoDFE3DOFglobalTL_dyn(nodes,nodes_c,Nel,Nnodes,elems,materials,nodloads,t)
% Total Lagrangian formulation (Large deformation)
% Input:
%        nodes    : reference position
%        nodes_c  : current position
%        Nel      : total number of elements
%        Nnodes   : total number of nodes
%        elems    : element information
%        materials: material information
%        nodloads : nodal loads
%        t        : current time
% Output:
%        M   : Mass matrix
%        fint: Internal force vector
%        D   : Tangent damping matrix
%        K   : Tangent stiffness matrix
%        fext: External force vector


% % Initialize the global mass, damping, stiffness matrix and load vector
% D    = sparse(3*Nnodes,3*Nnodes);
% K    = sparse(3*Nnodes,3*Nnodes);
% fint = sparse(3*Nnodes,1);
% fext = sparse(3*Nnodes,1);

indx = 0; indxf = 0;
for iel = 1:Nel
    elnodes = elems(iel).conn;
    nodexy = nodes(elnodes,:);
    nodexy_c = nodes_c(elnodes,:);
    elmatnum = elems(iel).matnum;    
    typ = materials(elmatnum).typ;
    Emat = materials(elmatnum).E;
    Imat = materials(elmatnum).I;
    Amat = materials(elmatnum).A;
    bxy = [elems(iel).bxyz{1}(t); elems(iel).bxyz{2}(t); elems(iel).bxyz{2}(t)];
    if isempty(elems(iel).edgeloads)
        edgeloads = [];
    else
        edgeloads = [elems(iel).edgeloads.edge elems(iel).edgeloads.func{1}(t)  elems(iel).edgeloads.func{2}(t)];
    end    
    Nelnodes = length(elnodes);

    % Get the element mass & stiffness matrix for the current element
    if strcmp(elems(iel).typ,'B3')
        [fintel, Del, Kel, fextel] = TwoDB3elementTL(nodexy, nodexy_c, typ, Emat, Imat, Amat, bxy, edgeloads);
    end

    % Assemble the element mass & stiffness matrix into the global mass & stiffness matrix M & K
    eldofs = [3*elnodes-1 ; 3*elnodes];
    eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
    
    ind(indx+(1:(3*Nelnodes)^2)) = kron(ones(3*Nelnodes,1),eldofs');
    jnd(indx+(1:(3*Nelnodes)^2)) = kron(eldofs',ones(3*Nelnodes,1));    
    indf(indxf+(1:(3*Nelnodes))) = eldofs';
    
    Dund(indx+(1:(3*Nelnodes)^2)) = reshape(Del,numel(Del),1);
    Kund(indx+(1:(3*Nelnodes)^2)) = reshape(Kel,numel(Kel),1);
    fintund(indxf+(1:(3*Nelnodes))) = fintel;
    fextund(indxf+(1:(3*Nelnodes))) = fextel;

    indx = indx + (3*Nelnodes)^2; indxf = indxf + (3*Nelnodes);
end
D = sparse(ind,jnd,Dund,3*Nnodes,3*Nnodes);
K = sparse(ind,jnd,Kund,3*Nnodes,3*Nnodes);
fint = sparse(indf,1,fintund,3*Nnodes,1);
fext = sparse(indf,1,fextund,3*Nnodes,1);

% Add any nodal loads
for inodloads = 1:size(nodloads.node,1)
    nodenum = nodloads.node(inodloads,1);
    fext(3*nodenum-2) = fext(3*nodenum-2) + nodloads.func{inodloads,1}(t);
    fext(3*nodenum-1) = fext(3*nodenum-1) + nodloads.func{inodloads,2}(t);
    fext(3*nodenum)   = fext(3*nodenum)   + nodloads.func{inodloads,3}(t);
end

end