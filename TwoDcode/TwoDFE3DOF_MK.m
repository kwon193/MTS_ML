% FE code for a 2D Problem
% 3 dof at each node

% Read Input
[materials, Nnodes, Nel, nodes, elems, bcs, nodloads] = TwoDFE3DOFgetinput(strcat(pathname,inpfilename));

% Plot to check input
patchfaces = nan(Nel,9); % all element connectivities
for iel = 1:Nel
    elnodes = elems(iel).conn;
    if strcmp(elems(iel).typ,'T3')
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
            elnodes(3) ] ;
    elseif strcmp(elems(iel).typ,'T6')
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(4) ...
            elnodes(2) elnodes(5) elnodes(3) elnodes(6) ] ;
    elseif strcmp(elems(iel).typ,'Q4')
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
            elnodes(3) elnodes(4) ] ;
    elseif strcmp(elems(iel).typ,'Q8')
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(5) ...
            elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
            elnodes(8) ] ;
    elseif strcmp(elems(iel).typ,'Q9')
        patchfaces(iel,1:length(elnodes)-1) = [elnodes(1) elnodes(5) ...
            elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
            elnodes(8) ] ;
    elseif strcmp(elems(iel).typ,'B3') || strcmp(elems(iel).typ,'B3FP')
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2)] ;
    end
end
if CheckOpt==1
    scrsz = get(0,'ScreenSize'); figure('Position',scrsz);
    patch('Vertices',nodes,'Faces',patchfaces, ...
        'FaceVertexCData',zeros(Nnodes,1),'FaceColor','flat');
    axis equal;     hold on;
    % Plot Element numbers
    for iel = 1:Nel
        elnodes = elems(iel).conn;
        text(mean(nodes(elnodes,1)), mean(nodes(elnodes,2)),num2str(iel));
    end
    % Plot Node numbers
    for inod = 1:Nnodes
        text(nodes(inod,1), nodes(inod,2),num2str(inod));
    end
end

if CheckOpt==1
    inpcorrect = inputdlg({'Input OK?'},'Input Check Dialog Box',1,{'y'});
    if inpcorrect{1} ~= 'y'
        return;
    end
end

% Initialize the global mass & stiffness matrix and load vector
% M = sparse(3*Nnodes,3*Nnodes);
% K = sparse(3*Nnodes,3*Nnodes);
% f = sparse(3*Nnodes,1);

indx = 0; indxf = 0;
for iel = 1:Nel
    elnodes = elems(iel).conn;
    nodexyz = nodes(elnodes,:);
    elmatnum = elems(iel).matnum;
    if ~(strcmp(elems(iel).typ,'B3') || strcmp(elems(iel).typ,'B3FP'))
        [Dmat,rho] = TwoDFEgetDmat(materials, elmatnum);
    else
        Emat = materials(elmatnum).E;
        Imat = materials(elmatnum).I;
        Amat = materials(elmatnum).A;
        rho = materials(elmatnum).rho;
    end
    bxy = elems(iel).bxy;
    edgeloads = elems(iel).edgeloads;
    Nelnodes = length(elnodes);

    % Get the element mass & stiffness matrix for the current element
    if strcmp(elems(iel).typ,'T3')
        [Mel, Kel, fel] = TwoDT3element(nodexyz, Dmat, bxy, edgeloads, rho);
    elseif strcmp(elems(iel).typ,'T6')
%         [Mel, Kel, fel] = TwoDT6element(nodexyz, Dmat, bxy, edgeloads, rho);
        [Mel, Kel, fel] = TwoDT6exactelem(nodexyz, Dmat, bxy, edgeloads, rho);
    elseif strcmp(elems(iel).typ,'Q4')
        [Mel, Kel, fel] = TwoDQ4element(nodexyz, Dmat, bxy, edgeloads, rho);
    elseif strcmp(elems(iel).typ,'Q8')
        [Mel, Kel, fel] = TwoDQ8element(nodexyz, Dmat, bxy, edgeloads, rho);
    elseif strcmp(elems(iel).typ,'Q9')
        [Mel, Kel, fel] = TwoDQ9element(nodexyz, Dmat, bxy, edgeloads, rho);
    elseif strcmp(elems(iel).typ,'B3')
        [Mel, Kel, fel] = TwoDB3element(nodexyz, Emat, Imat, Amat, bxy, rho);
    elseif strcmp(elems(iel).typ,'B3FP')
        [Mel, Kel, fel] = TwoDB3FPelement(nodexyz, Emat, Imat, Amat, bxy, rho);
    end
    if ~(strcmp(elems(iel).typ,'B3') || strcmp(elems(iel).typ,'B3FP'))
        Mel = blkdiag(Mel, 0);
        Kel = blkdiag(Kel, 0);
        fel = [fel; 0];
    end

    % Assemble the element mass & stiffness matrix into the global mass & stiffness matrix M & K
    eldofs = [3*elnodes-2; 3*elnodes-1; 3*elnodes];
    eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
    % M(eldofs,eldofs) = M(eldofs,eldofs) + Mel;
    % K(eldofs,eldofs) = K(eldofs,eldofs) + Kel;
    % f(eldofs) = f(eldofs) + fel;

    ind(indx+(1:(3*Nelnodes)^2)) = kron(ones(3*Nelnodes,1),eldofs');
    jnd(indx+(1:(3*Nelnodes)^2)) = kron(eldofs',ones(3*Nelnodes,1));
    indf(indxf+(1:(3*Nelnodes))) = eldofs';

    Mund(indx+(1:(3*Nelnodes)^2)) = reshape(Mel,numel(Mel),1);
    Kund(indx+(1:(3*Nelnodes)^2)) = reshape(Kel,numel(Kel),1);
    fund(indxf+(1:(3*Nelnodes))) = fel;

    indx = indx + (3*Nelnodes)^2;
    indxf = indxf + (3*Nelnodes);
end
M = sparse(ind,jnd,Mund,3*Nnodes,3*Nnodes);
K = sparse(ind,jnd,Kund,3*Nnodes,3*Nnodes);
f = sparse(indf,1,fund,3*Nnodes,1);

% Add any nodal loads
for inodloads = 1:size(nodloads,1)
    nodenum = nodloads(inodloads,1);
    f(3*nodenum-2) = f(3*nodenum-2) + nodloads(inodloads,2);
    f(3*nodenum-1) = f(3*nodenum-1) + nodloads(inodloads,3);
    f(3*nodenum)   = f(3*nodenum)   + nodloads(inodloads,4);
end

% Apply boundary conditions
d = zeros(3*Nnodes,1);
doffree = [1:3*Nnodes]'; % All dofs
dofspec = [];
for ibc = 1:size(bcs,1)
    nodenum = bcs(ibc,1);
    if bcs(ibc,2) == 1
        dofspec = [dofspec; 3*nodenum-2];
        d(3*nodenum-2) = bcs(ibc,5);
    end
    if bcs(ibc,3) == 1
        dofspec = [dofspec; 3*nodenum-1];
        d(3*nodenum-1) = bcs(ibc,6);
    end
    if bcs(ibc,4) == 1
        dofspec = [dofspec; 3*nodenum  ];
        d(3*nodenum)   = bcs(ibc,7);
    end
end
doffree(dofspec) = []; % Delete specified dofs from All dofs