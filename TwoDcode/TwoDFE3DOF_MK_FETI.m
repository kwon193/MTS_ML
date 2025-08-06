% FE code for a 2D Problem with multi-subdomains
% 3 dof at each node

dim = 2; dof = 3;

Generate_Mat_opt = 1; % 1 - adding compoenets / 0 - use sparse

% Read Input
[materials, Nnodes, Nel, nodes, elems, bcs, nodloads] = TwoDFE3DOFgetinput(strcat(pathname,inpfilename));

% Partitioned Domain
for is = 1:Ns; S(is).nodes = zeros(0,dim); S(is).Nel = 0; end
for iel = 1:Nel
    elnodes = elems(iel).conn; xybar = mean(nodes(elnodes,:));
    for is = 1:Ns
        temp = 1;
        for js = is+1:Ns; if ~isempty(I(S2I(is,js)).Func); if I(S2I(is,js)).Func(xybar(1),xybar(2)) > 0; temp = 0; end; end; end
        for js = 1:is-1; if ~isempty(I(S2I(js,is)).Func); if I(S2I(js,is)).Func(xybar(1),xybar(2)) <= 0; temp = 0; end; end; end
        if temp==1
            S(is).Nel = S(is).Nel + 1;
            S(is).elems(S(is).Nel).typ = elems(iel).typ;
            S(is).elems(S(is).Nel).matnum = elems(iel).matnum;
            S(is).elems(S(is).Nel).bxy = elems(iel).bxy;
            S(is).elems(S(is).Nel).conn = elnodes;
            S(is).elems(S(is).Nel).edgeloads = elems(iel).edgeloads;
        end
    end
end

% Renumbering nodes in each subdomains
for is = 1:Ns
    S(is).S2W = []; % Vector: Subdomains node ordering to Whole domain node ordering
    for iel = 1:S(is).Nel; S(is).S2W = [S(is).S2W; S(is).elems(iel).conn']; end
    S(is).S2W = unique(S(is).S2W);
    S(is).W2S = sparse(Nnodes,1);  % Vector: Whole domain node ordering to Subdomains node ordering
    for inod = 1:Nnodes; temp = find(S(is).S2W==inod); if isempty(temp); temp = 0; end; S(is).W2S(inod) = temp; end
end
for is = 1:Ns; for iel = 1:S(is).Nel % Renumbering nodes in each subdomains
    S(is).elems(iel).conn = S(is).W2S(S(is).elems(iel).conn)';
end; S(is).nodes = nodes(S(is).S2W,:); S(is).Nnodes = size(S(is).nodes,1); end

% Subdomain sets of each nodes
W2S = [S(1:Ns).W2S];
SubSetNodes = nan(Nnodes,Ns);
for inod = 1:Nnodes
    temp = find(W2S(inod,:)~=0);
    SubSetNodes(inod,1:length(temp)) = temp;
end
NSubSetNodes = sum(~isnan(SubSetNodes),2); % Number of subdomains

% Find overlapping nodes
for is = 1:Ns; for js = is+1:Ns
    I(S2I(is,js)).nodes = nodes(find(W2S(:,is)~=0 & W2S(:,js)~=0),:);
end; end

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

if CheckOpt==1; figure('Position',scrsz); ColorIndex = lines(2*Ns); end
for is = 1:Ns
    S(is).patchfaces = nan(S(is).Nel,9); % all element connectivities
    for iel = 1:S(is).Nel
        elnodes = S(is).elems(iel).conn;
        switch S(is).elems(iel).typ
            case {'T3'}
                S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
                    elnodes(3) ] ;
            case {'T6'}
                S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(4) ...
                    elnodes(2) elnodes(5) elnodes(3) elnodes(6) ] ;
            case {'Q4'}
                S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2) ...
                    elnodes(3) elnodes(4) ] ;
            case {'Q8'}
                S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(5) ...
                    elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
                    elnodes(8) ] ;
            case {'Q9'}
                S(is).patchfaces(iel,1:length(elnodes)-1) = [elnodes(1) elnodes(5) ...
                    elnodes(2) elnodes(6) elnodes(3) elnodes(7) elnodes(4) ...
                    elnodes(8) ] ;
            case {'B3','B3FP'}
    	        S(is).patchfaces(iel,1:length(elnodes)) = [elnodes(1) elnodes(2)] ;
        end
    end
    if CheckOpt==1
        patch('Vertices',S(is).nodes,'Faces',S(is).patchfaces, ...
            'FaceVertexCData',is*ones(S(is).Nnodes,1),'FaceColor','flat');
        axis equal;     hold on; alpha(0.3);
        % Plot Element numbers
        for iel = 1:S(is).Nel
            elnodes = S(is).elems(iel).conn;
            text(mean(S(is).nodes(elnodes,1)), mean(S(is).nodes(elnodes,2)),strcat('S',num2str(is),'.',num2str(iel)),'color',ColorIndex(is+Ns,:));
        end
        % Plot Node numbers
        for inod = 1:S(is).Nnodes
            text(S(is).nodes(inod,1), S(is).nodes(inod,2),strcat('S',num2str(is),'.',num2str(inod)),'color',ColorIndex(is,:));
        end
    end
end

if CheckOpt==1
    inpcorrect = inputdlg({'Input OK?'},'Input Check Dialog Box',1,{'y'});
    if inpcorrect{1} ~= 'y'
        return;
    end
end

%%%%% Connectivity Matrix %%%%%
% node numbering in whole domain
AllINode = [];
for is = 1:Ns; for js = is+1:Ns
    I(S2I(is,js)).NodeWhole = find(W2S(:,is)~=0 & W2S(:,js)~=0);
    if length(I(S2I(is,js)).NodeWhole)==1; I(S2I(is,js)).NodeWhole = []; end
    AllINode = [AllINode; I(S2I(is,js)).NodeWhole];
end; end
uniqeAllINode = unique(AllINode);
temp = uniqeAllINode(find(histc(AllINode,uniqeAllINode)>2)); % Find which nodes shared more than 2 subdomains
for ind = 1:length(temp); for iI = 1:Ns*(Ns-1)
    tempfind = find(I(iI).NodeWhole==temp(ind));
    if ~isempty(tempfind); I(iI).NodeWhole(tempfind) = []; break; end
end; end

for is = 1:Ns; for js = is+1:Ns
    I(S2I(is,js)).Nlambda = dof*length(I(S2I(is,js)).NodeWhole);
    I(S2I(is,js)).doflambda = [1:I(S2I(is,js)).Nlambda]';
    I(S2I(is,js)).S(is).ConJ = W2S(I(S2I(is,js)).NodeWhole,is);
    if dof == 2
        I(S2I(is,js)).S(is).ConJ = [2*I(S2I(is,js)).S(is).ConJ-1; 2*I(S2I(is,js)).S(is).ConJ];
    elseif dof == 3
    	I(S2I(is,js)).S(is).ConJ = [3*I(S2I(is,js)).S(is).ConJ-2; 3*I(S2I(is,js)).S(is).ConJ-1; 3*I(S2I(is,js)).S(is).ConJ];
    end
    I(S2I(is,js)).S(is).ConJ = unique(I(S2I(is,js)).S(is).ConJ);
    I(S2I(is,js)).S(js).ConJ = W2S(I(S2I(is,js)).NodeWhole,js);
    if dof == 2
        I(S2I(is,js)).S(js).ConJ = [2*I(S2I(is,js)).S(js).ConJ-1; 2*I(S2I(is,js)).S(js).ConJ];
    elseif dof == 3
        I(S2I(is,js)).S(js).ConJ = [3*I(S2I(is,js)).S(js).ConJ-2; 3*I(S2I(is,js)).S(js).ConJ-1; 3*I(S2I(is,js)).S(js).ConJ];
    end
    I(S2I(is,js)).S(js).ConJ = unique(I(S2I(is,js)).S(js).ConJ);
    I(S2I(is,js)).S(is).Con = sparse(I(S2I(is,js)).doflambda,I(S2I(is,js)).S(is).ConJ,ones(I(S2I(is,js)).Nlambda,1),I(S2I(is,js)).Nlambda,dof*S(is).Nnodes);
    I(S2I(is,js)).S(js).Con = sparse(I(S2I(is,js)).doflambda,I(S2I(is,js)).S(js).ConJ,-ones(I(S2I(is,js)).Nlambda,1),I(S2I(is,js)).Nlambda,dof*S(js).Nnodes);
end; end

%%% Properties in each Subdomain
for is = 1:Ns    
    % Initialize the global mass & stiffness matrix and load vector
	if Generate_Mat_opt
		S(is).M = sparse(dof*S(is).Nnodes,dof*S(is).Nnodes);
		S(is).K = sparse(dof*S(is).Nnodes,dof*S(is).Nnodes);
		S(is).f = sparse(dof*S(is).Nnodes,1);
	end
    if isfield(S,'M_chos'); M_chos = S(is).M_chos; else; M_chos = 1; end
    S(is).maxw = 0;
	indx = 0; indxf = 0;

    for iel = 1:S(is).Nel
        elnodes = full(S(is).elems(iel).conn);
        nodexyz = S(is).nodes(elnodes,:);
        elmatnum = S(is).elems(iel).matnum;
        if ~(strcmp(elems(iel).typ,'B3') || strcmp(elems(iel).typ,'B3FP'))
            [Dmat,rho] = TwoDFEgetDmat(materials, elmatnum);
        else
            Emat = materials(elmatnum).E;
            Imat = materials(elmatnum).I;
            Amat = materials(elmatnum).A;
            rho = materials(elmatnum).rho;
        end
        bxy = S(is).elems(iel).bxy;
        edgeloads = S(is).elems(iel).edgeloads;
        Nelnodes = length(elnodes);        

        % Get the element mass & stiffness matrix for the current element
        switch S(is).elems(iel).typ
            case {'T3'}
                [Mel, Kel, fel] = TwoDT3element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
            case {'T6'}
        %         [Mel, Kel, fel] = TwoDT6element(nodexyz, Dmat, bxy, edgeloads, rho);
                [Mel, Kel, fel] = TwoDT6exactelem(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
            case {'Q4'}
                [Mel, Kel, fel] = TwoDQ4element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
            case {'Q8'}
                [Mel, Kel, fel] = TwoDQ8element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
            case {'Q9'}
                [Mel, Kel, fel] = TwoDQ9element(nodexyz, Dmat, bxy, edgeloads, rho, M_chos);
            case {'B3'}
                alpha_lumped = 1/78; mu = 1; % HRZ lumping
                [Mel, Kel, fel] = TwoDB3element(nodexyz, Emat, Imat, Amat, bxy, rho, alpha_lumped, mu);
	        case {'B3FP'}
                    alpha_lumped = 1/78; mu = 1; % HRZ lumping
	            [Mel, Kel, fel] = TwoDB3FPelement(nodexyz, Emat, Imat, Amat, bxy, rho, alpha_lumped, mu);
        end
        if ~(strcmp(elems(iel).typ,'B3') || strcmp(elems(iel).typ,'B3FP'))
            Mel = blkdiag(Mel, 0);
            Kel = blkdiag(Kel, 0);
            fel = [fel; 0];
        end
        
        % Assemble the element mass & stiffness matrix into the global mass & stiffness matrix M & K
        if dof == 1
            eldofs = elnodes;
        elseif dof == 2
	    eldofs = [2*elnodes-1; 2*elnodes];
	elseif dof == 3
	    eldofs = [3*elnodes-2; 3*elnodes-1; 3*elnodes];
        end
	eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
	if Generate_Mat_opt			
		S(is).M(eldofs,eldofs) = S(is).M(eldofs,eldofs) + Mel;
		S(is).K(eldofs,eldofs) = S(is).K(eldofs,eldofs) + Kel;
		S(is).f(eldofs) = S(is).f(eldofs) + fel;
	else
		ind(indx+(1:(dof*Nelnodes)^2)) = kron(ones(2*Nelnodes,1),eldofs');
		jnd(indx+(1:(dof*Nelnodes)^2)) = kron(eldofs',ones(2*Nelnodes,1));
		indf(indxf+(1:(dof*Nelnodes))) = eldofs';
		
		Mund(indx+(1:(dof*Nelnodes)^2)) = reshape(Mel,numel(Mel),1);
		Kund(indx+(1:(dof*Nelnodes)^2)) = reshape(Kel,numel(Kel),1);
		fund(indxf+(1:(dof*Nelnodes))) = fel;

		indx = indx + (dof*Nelnodes)^2; indxf = indxf + (dof*Nelnodes);
	end

    end
	if ~Generate_Mat_opt
		S(is).M = sparse(ind,jnd,Mund,dof*S(is).Nnodes,dof*S(is).Nnodes);
		S(is).K = sparse(ind,jnd,Kund,dof*S(is).Nnodes,dof*S(is).Nnodes);
		S(is).f = sparse(indf,1,fund,dof*S(is).Nnodes,1);
		clear ind jnd indf Mund Kund fund
    end
	
    % Add any nodal loads
    if ~isempty(nodloads)
        S(is).nodloads = [S(is).W2S(nodloads(:,1)) nodloads(:,2:dof+1)./NSubSetNodes(nodloads(:,1))];
        S(is).nodloads(find(S(is).nodloads(:,1)==0),:) = [];
    else; S(is).nodloads = []; end
    for inodloads = 1:size(S(is).nodloads,1)
        nodenum = S(is).nodloads(inodloads,1);
        if dof == 1
            S(is).f(nodenum) = S(is).f(nodenum) + S(is).nodloads(inodloads,2);
        elseif dof == 2
            S(is).f(2*nodenum-1) = S(is).f(2*nodenum-1) + S(is).nodloads(inodloads,2);
            S(is).f(2*nodenum)   = S(is).f(2*nodenum)   + S(is).nodloads(inodloads,3);
        elseif dof == 3
            S(is).f(3*nodenum-2) = S(is).f(3*nodenum-2) + S(is).nodloads(inodloads,2);
            S(is).f(3*nodenum-1) = S(is).f(3*nodenum-1) + S(is).nodloads(inodloads,3);
            S(is).f(3*nodenum)   = S(is).f(3*nodenum)   + S(is).nodloads(inodloads,4);
        end
    end
    
    % Apply boundary conditions
    if ~isempty(bcs)
        S(is).bcs = [S(is).W2S(bcs(:,1)) bcs(:,2:1+2*dof)]; % Subdomains
        S(is).bcs(find(S(is).bcs(:,1)==0),:) = [];
    else; S(is).bcs = []; end
    
    S(is).d = sparse(dof*S(is).Nnodes,1);
    S(is).doffree = [1:dof*S(is).Nnodes]'; % All dofs
    S(is).dofspec = [];
    for ibc = 1:size(S(is).bcs,1)
        nodenum = S(is).bcs(ibc,1);
        if dof == 1
            if S(is).bcs(ibc,2) == 1
   	        S(is).dofspec = [S(is).dofspec; nodenum];
	        S(is).d(nodenum) = S(is).bcs(ibc,3);
	    end
        elseif dof == 2
            if S(is).bcs(ibc,2) == 1
                S(is).dofspec = [S(is).dofspec; 2*nodenum-1];
               S(is).d(2*nodenum-1) = S(is).bcs(ibc,4);
            end
            if S(is).bcs(ibc,3) == 1
               S(is).dofspec = [S(is).dofspec; 2*nodenum  ];
               S(is).d(2*nodenum)   = S(is).bcs(ibc,5);
            end
        elseif dof == 3
            if S(is).bcs(ibc,2) == 1
                S(is).dofspec = [S(is).dofspec; 3*nodenum-2];
               S(is).d(3*nodenum-2) = S(is).bcs(ibc,5);
            end
            if S(is).bcs(ibc,3) == 1
                S(is).dofspec = [S(is).dofspec; 3*nodenum-1];
               S(is).d(3*nodenum-1) = S(is).bcs(ibc,6);
            end
            if S(is).bcs(ibc,4) == 1
               S(is).dofspec = [S(is).dofspec; 3*nodenum  ];
               S(is).d(3*nodenum)   = S(is).bcs(ibc,7);
            end
        end
    end
    S(is).doffree(S(is).dofspec) = []; % Delete specified dofs from All dofs    
    for js = is+1:Ns  % Interfaces
        I(S2I(is,js)).bcs = zeros(0,1+2*dof);
        for ind = 1:size(bcs,1); if ~isempty(find(I(S2I(is,js)).NodeWhole==bcs(ind,1)))
            I(S2I(is,js)).bcs = [I(S2I(is,js)).bcs; find(I(S2I(is,js)).NodeWhole==bcs(ind,1)) bcs(ind,2:1+2*dof)];
        end; end
        I(S2I(is,js)).doffree = [1:I(S2I(is,js)).Nlambda]';
        I(S2I(is,js)).dofspec = [];
        for ibc = 1:size(I(S2I(is,js)).bcs,1)
            nodenum = I(S2I(is,js)).bcs(ibc,1);
            if dof == 1
                if I(S2I(is,js)).bcs(ibc,2) == 1
                    I(S2I(is,js)).dofspec = [I(S2I(is,js)).dofspec; nodenum  ];
                end
            elseif dof == 2
                if I(S2I(is,js)).bcs(ibc,2) == 1
                    I(S2I(is,js)).dofspec = [I(S2I(is,js)).dofspec; 2*nodenum-1];
                end
                if I(S2I(is,js)).bcs(ibc,3) == 1
                    I(S2I(is,js)).dofspec = [I(S2I(is,js)).dofspec; 2*nodenum  ];
                end
            elseif dof == 3
                if I(S2I(is,js)).bcs(ibc,2) == 1
                    I(S2I(is,js)).dofspec = [I(S2I(is,js)).dofspec; 3*nodenum-2];
                end
                if I(S2I(is,js)).bcs(ibc,3) == 1
                    I(S2I(is,js)).dofspec = [I(S2I(is,js)).dofspec; 3*nodenum-1];
                end
                if I(S2I(is,js)).bcs(ibc,4) == 1
                    I(S2I(is,js)).dofspec = [I(S2I(is,js)).dofspec; 3*nodenum  ];
                end
            end
        end
        I(S2I(is,js)).doffree(I(S2I(is,js)).dofspec) = []; % Delete specified dofs from All dofs    
    end
end
