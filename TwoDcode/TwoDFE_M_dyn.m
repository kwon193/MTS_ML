% FE code for a 2D Problem

% Read Input
[materials, Nnodes, Nel, nodes, elems, bcs, nodloads] = TwoDFEgetinput_dyn(strcat(pathname,inpfilename));

% Plot to check input
patchfaces = nan(6*Nel,9); % all element connectivities
for iel = 1:Nel
    elnodes = elems(iel).conn;
    if elems(iel).typ == 'T3'
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
            elnodes(3) ] ;
    elseif elems(iel).typ == 'T6'
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(4) ...
            elnodes(2) elnodes(5) elnodes(3) elnodes(6) ] ;
    elseif elems(iel).typ == 'Q4'
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
            elnodes(3) elnodes(4) ] ;
    elseif elems(iel).typ == 'Q8'
        patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(5) ...
            elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
            elnodes(8) ] ;
    elseif elems(iel).typ == 'Q9'
        patchfaces(iel,1:length(elnodes)-1) = [elnodes(1) elnodes(5) ...
            elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
            elnodes(8) ] ;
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
% M = sparse(2*Nnodes,2*Nnodes);

indx = 0;
for iel = 1:Nel
    elnodes = elems(iel).conn;
    nodexyz = nodes(elnodes,:);
    elmatnum = elems(iel).matnum;
    rho = materials(elmatnum).rho;
    Nelnodes = length(elnodes);

    % Get the element mass & stiffness matrix for the current element
	if elems(iel).typ == 'T3'
        [Mel] = TwoDT3elementM(nodexyz, rho);
    elseif elems(iel).typ == 'T6'
%         [Mel, Kel, fel] = TwoDT6elementM(nodexyz, rho);
        [Mel] = TwoDT6exactelemM(nodexyz, rho);
    elseif elems(iel).typ == 'Q4'
        [Mel] = TwoDQ4elementM(nodexyz, rho);
    elseif elems(iel).typ == 'Q8'
        [Mel] = TwoDQ8elementM(nodexyz, rho);
    elseif elems(iel).typ == 'Q9'
        [Mel] = TwoDQ9elementM(nodexyz, rho);
    end
	
    % Assemble the element mass & stiffness matrix into the global mass & stiffness matrix M & K
    eldofs = [2*elnodes-1 ; 2*elnodes];
    eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
%     M(eldofs,eldofs) = M(eldofs,eldofs) + Mel;
    
    ind(indx+(1:(2*Nelnodes)^2)) = kron(ones(2*Nelnodes,1),eldofs');
    jnd(indx+(1:(2*Nelnodes)^2)) = kron(eldofs',ones(2*Nelnodes,1));
    
    Mund(indx+(1:(2*Nelnodes)^2)) = reshape(Mel,numel(Mel),1);

    indx = indx + (2*Nelnodes)^2;
end
M = sparse(ind,jnd,Mund,2*Nnodes,2*Nnodes);

% Apply boundary conditions
d = zeros(2*Nnodes,1);
v = zeros(2*Nnodes,1);
doffree = [1:2*Nnodes]'; % All dofs
dofspec = [];
for ibc = 1:size(bcs.bcs,1)
    nodenum = bcs.bcs(ibc,1);
    if bcs.bcs(ibc,2) == 1
        dofspec = [dofspec; 2*nodenum-1];
        d(2*nodenum-1) = bcs.disfunc{ibc,1}(0);
        v(2*nodenum-1) = bcs.velfunc{ibc,1}(0);
    end
    if bcs.bcs(ibc,3) == 1
        dofspec = [dofspec; 2*nodenum  ];
        d(2*nodenum)   = bcs.disfunc{ibc,2}(0);
        v(2*nodenum)   = bcs.velfunc{ibc,2}(0);
    end
end
doffree(dofspec) = []; % Delete specified dofs from All dofs