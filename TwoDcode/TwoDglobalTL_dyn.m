function [fint,D,K,fext] = TwoDFEglobalTL_dyn(nodes,nodes_c,Nel,Nnodes,elems,materials,nodloads,t)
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
% D    = sparse(2*Nnodes,2*Nnodes);
% K    = sparse(2*Nnodes,2*Nnodes);
% fint = sparse(2*Nnodes,1);
% fext = sparse(2*Nnodes,1);

indx = 0; indxf = 0;
for iel = 1:Nel
    elnodes = elems(iel).conn;
    nodexy = nodes(elnodes,:);
    nodexy_c = nodes_c(elnodes,:);
    elmatnum = elems(iel).matnum;    
    typ = materials(elmatnum).typ;
    E = materials(elmatnum).E;
    nu = materials(elmatnum).nu;
    bxy = [elems(iel).bxyz{1}(t); elems(iel).bxyz{2}(t)];
    if isempty(elems(iel).edgeloads)
        edgeloads = [];
    else
        edgeloads = [elems(iel).edgeloads.edge elems(iel).edgeloads.func{1}(t)  elems(iel).edgeloads.func{2}(t)];
    end    
    Nelnodes = length(elnodes);

    % Get the element mass & stiffness matrix for the current element
    if strcmp(elems(iel).typ,'T3')
        [fintel, Del, Kel, fextel] = TwoDT3elementTL(nodexy, nodexy_c, typ, E, nu, bxy, edgeloads);
    elseif strcmp(elems(iel).typ,'Q4')
        [fintel, Del, Kel, fextel] = TwoDQ4elementTL(nodexy, nodexy_c, typ, E, nu, bxy, edgeloads);
    end

    % Assemble the element mass & stiffness matrix into the global mass & stiffness matrix M & K
    eldofs = [2*elnodes-1 ; 2*elnodes];
    eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
%     D(eldofs,eldofs) = D(eldofs,eldofs) + Del;
%     K(eldofs,eldofs) = K(eldofs,eldofs) + Kel;
%     fint(eldofs) = fint(eldofs) + fintel;
%     fext(eldofs) = fext(eldofs) + fextel;
    
    ind(indx+(1:(2*Nelnodes)^2)) = kron(ones(2*Nelnodes,1),eldofs');
    jnd(indx+(1:(2*Nelnodes)^2)) = kron(eldofs',ones(2*Nelnodes,1));    
    indf(indxf+(1:(2*Nelnodes))) = eldofs';
    
    Dund(indx+(1:(2*Nelnodes)^2)) = reshape(Del,numel(Del),1);
    Kund(indx+(1:(2*Nelnodes)^2)) = reshape(Kel,numel(Kel),1);
    fintund(indxf+(1:(2*Nelnodes))) = fintel;
    fextund(indxf+(1:(2*Nelnodes))) = fextel;

    indx = indx + (2*Nelnodes)^2; indxf = indxf + (2*Nelnodes);
end
D = sparse(ind,jnd,Dund,2*Nnodes,2*Nnodes);
K = sparse(ind,jnd,Kund,2*Nnodes,2*Nnodes);
fint = sparse(indf,1,fintund,2*Nnodes,1);
fext = sparse(indf,1,fextund,2*Nnodes,1);

% Add any nodal loads
for inodloads = 1:size(nodloads.node,1)
    nodenum = nodloads.node(inodloads,1);
    fext(2*nodenum-1) = fext(2*nodenum-1) + nodloads.func{inodloads,1}(t);
    fext(2*nodenum)   = fext(2*nodenum)   + nodloads.func{inodloads,2}(t);
end

end