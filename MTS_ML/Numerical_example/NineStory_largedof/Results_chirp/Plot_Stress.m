% plot stress
clc; clear all; close all;


% Load_file = {'Sol_TR_ref.mat';    0; 'UTS_ref'};
% Load_file = {'Sol_VC-TR_ref.mat'; 1; 'MTS_ref'};
% Load_file = {'Sol_TR.mat'; 0; 'UTS'};
% Load_file = {'Sol_VC-TR.mat'; 1; 'MTS'};
Load_file = {'Sol_ML_MTS_L_order.mat'; 1; 'ML-MTS-L-stiff-flex'};
% Load_file = {'Sol_ML_MTS_L.mat'; 1; 'ML-MTS-L'};
% Load_file = {'Sol_ML_MTS_d.mat'; 1; 'ML-MTS-d'};
% Load_file = {'Sol_ML_MTS_v.mat'; 1; 'ML-MTS-v'};
% Load_file = {'Sol_ML_MTS_a.mat'; 1; 'ML-MTS-a'};
% Load_file = {'Sol_ML_MTS_x.mat'; 1; 'ML-MTS-x'};
% Load_file = {'Sol_ML_d.mat'; 0; 'ML-d'};
% Load_file = {'Sol_ML_v.mat'; 0; 'ML-v'};
% Load_file = {'Sol_ML_a.mat'; 0; 'ML-a'};
% Load_file = {'Sol_ML_x.mat'; 0; 'ML-x'};

save_dt = 0.01; % time steps for plot
magamp = 5e1; % magnitude of displacement amplification
scrsz = [80 80 1050 450]; % size of window for plotting
save_opt = 0; % save or not

%% Load geometry, solutions
run('../../etc/defaultfont.m')
run('../../etc/addingpath.m')

load("../Make_MK/FE2dB3-NineStory-geometry_info.mat")
load("../Make_MK/FE2dB3-Beam-INP.mat");
load(Load_file{1})

if exist('a_history_NN','var')
    time_UTS = time_dt_NN;
    d_UTS = d_history_NN;
    v_UTS = v_history_NN;
    a_UTS = a_history_NN;
    clear time_dt_NN d_history_NN v_history_NN a_history_NN
end 

if exist('a_ref','var')
    time_UTS = time_ref;
    d_UTS = d_ref;
    v_UTS = v_ref;
    a_UTS = a_ref;
    clear time_ref d_ref v_ref a_ref
end 

if exist('aa_history_NN','var')
    time_dta = time_dta_NN;
    time_dtb = time_dtb_NN;
    time_lambda = time_lambda_NN;
    da_history = da_history_NN;
    va_history = va_history_NN;
    aa_history = aa_history_NN;
    db_history = db_history_NN;
    vb_history = vb_history_NN;
    ab_history = ab_history_NN;
    lambda_history = lambda_history_NN;
    clear time_dta_NN time_dtb_NN time_lambda_NN da_history_NN va_history_NN aa_history_NN db_history_NN vb_history_NN ab_history_NN lambda_history_NN
end

if exist('aa_history_ref','var')
    time_dta = time_dta_ref;
    time_dtb = time_dtb_ref;
    time_lambda = time_lambda_ref;
    da_history = da_history_ref;
    va_history = va_history_ref;
    aa_history = aa_history_ref;
    db_history = db_history_ref;
    vb_history = vb_history_ref;
    ab_history = ab_history_ref;
    lambda_history = lambda_history_ref;
    clear time_dta_ref time_dtb_ref time_lambda_ref da_history_ref va_history_ref aa_history_ref db_history_ref vb_history_ref ab_history_ref lambda_history_ref
end


%% Plot
fig1=figure('Position',scrsz,'color','white');

xmin = min(nodes(:,1)); xmax = max(nodes(:,1));
ymin = min(nodes(:,2)); ymax = max(nodes(:,2));
xmin = xmin - (xmax-xmin)*0.2; xmax = xmax + (xmax-xmin)*0.2;
ymin = ymin - (ymax-ymin)*0.2; ymax = ymax + (ymax-ymin)*0.2;

if Load_file{2} == 0 % for UTS
    dt = time_dt(2);
    T = time_dt(end);
    save_num_t = floor(T/save_dt);
    time_dt_save = (0:save_num_t)*save_dt;

    [~, closestIndex] = min(abs(time_dt - time_dt_save));
    save_plot_ind = unique(closestIndex);

    nodes_x = nodes(:,1); nodes_y = nodes(:,2);
    x_order = find(mod(doffree,3)==1); y_order = find(mod(doffree,3)==2);
    x_doffree = doffree(x_order); y_doffree = doffree(y_order);
    
    ctplot = 0;
    for indx = 1:1:length(time_dt)
        clf;
        t_inst = time_dt(indx);
        
        dtotal = zeros(1,Nnodes*3);
        dtotal(doffree) = d_history(indx,:);
    
        nodes_new = [nodes_x + magamp*dtotal(1:3:end)', nodes_y + magamp*dtotal(2:3:end)'];
    
        % Element stresses
        % elemstrs = zeros(Nel,3);
        elemstrsV = zeros(Nel,1);
        % nodalstrs = zeros(Nnodes,3); 
        nodalstrsV = zeros(Nnodes,1); 
        nodalcount = zeros(Nnodes,1); % For averaging the stresses
    
        for iel = 1:Nel
            elnodes = elems(iel).conn;
            nodexyz = nodes(elnodes,:);        
            elmatnum = elems(iel).matnum;
            if ~(strcmp(elems(iel).typ,'B3') || strcmp(elems(iel).typ,'B3FP'))
                [Dmat,rho] = TwoDFEgetDmat(materials, elmatnum);
            else
                E = materials(elmatnum).E;
                I = materials(elmatnum).I;
                A = materials(elmatnum).A;
                rho = materials(elmatnum).rho;
                ytop = materials(elmatnum).ytop;
                ybot = materials(elmatnum).ybot;
                Qcen = materials(elmatnum).Qcen;
                b = materials(elmatnum).b;
            end
            eldofs = [3*elnodes-2; 3*elnodes-1; 3*elnodes];
            eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
        
            % Get the element mass & stiffness matrix for the current element
            if strcmp(elems(iel).typ,'B3')
                [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3elempost(dtotal(eldofs), nodexyz, E, I, ytop, ybot, Qcen, b);
            elseif strcmp(elems(iel).typ,'B3FP')
                [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3FPelempost(dtotal(eldofs), nodexyz, E, I, ytop, ybot, Qcen, b);
            end
            % elemstrs(iel,:) = mean(strs);
            elemstrsV(iel,:) = mean(strsV_cen);
            % nodalstrs(elnodes,:) = nodalstrs(elnodes,:) + strs;
            nodalstrsV(elnodes,:) = nodalstrsV(elnodes,:) + strsV_cen;
            nodalcount(elnodes) = nodalcount(elnodes)+1;
        end
        % nodalstrs(:,1) = nodalstrs(:,1)./nodalcount; % Averaging the stresses
	    % nodalstrs(:,2) = nodalstrs(:,2)./nodalcount;
	    % nodalstrs(:,3) = nodalstrs(:,3)./nodalcount;
        nodalstrsV = nodalstrsV./nodalcount;
    
        % patch('Vertices',nodes,'Faces',patchfaces, ...
        % 'FaceVertexCData',zeros(Nnodes,1),'FaceColor','flat','EdgeColor','k','LineStyle','--');
        % axis equal;     hold on;
        patch('Vertices',nodes_new,'Faces',patchfaces, ...
        'FaceVertexCData',nodalstrsV,'FaceColor','flat','LineStyle','-','EdgeColor','interp','linewidth',1);
        axis equal;     hold on;
        
        
        cb = colorbar();
        title(strcat('$t = ',num2str(t_inst), '$ sec'));
        xlim([xmin xmax]); ylim([ymin ymax]);
        set(gca,'FontName','TimesNewRoman','FontSize',20);
        xlabel('(m)','Interpreter','latex','fontsize',20,'fontname','timesnewroman');
        ylabel('(m)','Interpreter','latex','fontsize',20,'fontname','timesnewroman');
        ylabel(cb,'Von Mises stress (Pa)','FontSize',20,'Rotation',270)
        
        dim = [0.12, 0.15, 0.1, 0.1];
        annotation('textbox',dim,'String',strcat('Magnification factor: ',num2str(magamp)),'FitBoxToText','on','FontSize',15,'EdgeColor','none')
    
    
    
        drawnow;
    
        if save_opt && (any(indx==save_plot_ind) || isempty(save_plot_ind))
            ctplot = ctplot+1;
            filename = strcat(Load_file{1},'_indx',num2str(indx,'%7.8d'));
            savefig(strcat('Contour_fig/',filename,'.fig')); saveas(gca,strcat('Contour_png/',filename,'.png'))
        end    
    
    end
else % for MTS
    mAB = round(time_dta(2)/time_dtb(2));
    T = time_dta(end);
    save_num_t = floor(T/save_dt);
    time_dt_save = (0:save_num_t)*save_dt;

    [~, closestIndex] = min(abs(time_dta - time_dt_save));
    save_plot_ind = unique(closestIndex);

    nodesA_x = nodesA(:,1); nodesA_y = nodesA(:,2);
    xA_order = find(mod(doffreeA,3)==1); yA_order = find(mod(doffreeA,3)==2);
    xA_doffree = doffree(xA_order); yA_doffree = doffreeA(yA_order);
    nodesB_x = nodesB(:,1); nodesB_y = nodesB(:,2);
    xB_order = find(mod(doffreeB,3)==1); yB_order = find(mod(doffreeB,3)==2);
    xB_doffree = doffree(xB_order); yB_doffree = doffreeA(yB_order);
    
    ctplot = 0;
    for indx = 1:1:length(time_dta)
        clf;
        t_inst = time_dta(indx);
        
        dtotalA = zeros(1,NnodesA*3);
        dtotalA(doffreeA) = da_history(indx,:)';
        dtotalB = zeros(1,NnodesB*3);
        dtotalB(doffreeB) = db_history((indx-1)*mAB+1,:)';
    
        nodesA_new = [nodesA_x + magamp*dtotalA(1:3:end)', nodesA_y + magamp*dtotalA(2:3:end)'];
        nodesB_new = [nodesB_x + magamp*dtotalB(1:3:end)', nodesB_y + magamp*dtotalB(2:3:end)'];
    
        % Element stresses
        elemstrsV = zeros(NelA,1);
        nodalstrsV = zeros(NnodesA,1); 
        nodalcount = zeros(NnodesA,1); % For averaging the stresses
    
        for iel = 1:NelA
            elnodes = elemsA(iel).conn;
            nodexyz = nodesA(elnodes,:);        
            elmatnum = elemsA(iel).matnum;
            if ~(strcmp(elemsA(iel).typ,'B3') || strcmp(elemsA(iel).typ,'B3FP'))
                [Dmat,rho] = TwoDFEgetDmat(materials, elmatnum);
            else
                E = materials(elmatnum).E;
                I = materials(elmatnum).I;
                A = materials(elmatnum).A;
                rho = materials(elmatnum).rho;
                ytop = materials(elmatnum).ytop;
                ybot = materials(elmatnum).ybot;
                Qcen = materials(elmatnum).Qcen;
                b = materials(elmatnum).b;
            end
            eldofs = [3*elnodes-2; 3*elnodes-1; 3*elnodes];
            eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
        
            % Get the element mass & stiffness matrix for the current element
            if strcmp(elemsA(iel).typ,'B3')
                [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3elempost(dtotalA(eldofs), nodexyz, E, I, ytop, ybot, Qcen, b);
            elseif strcmp(elemsA(iel).typ,'B3FP')
                [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3FPelempost(dtotalA(eldofs), nodexyz, E, I, ytop, ybot, Qcen, b);
            end
            elemstrsV(iel,:) = mean(strsV_cen);
            nodalstrsV(elnodes,:) = nodalstrsV(elnodes,:) + strsV_cen;
            nodalcount(elnodes) = nodalcount(elnodes)+1;
        end
        nodalstrsV = nodalstrsV./nodalcount;
    
        patch('Vertices',nodesA_new,'Faces',patchfacesA, ...
        'FaceVertexCData',nodalstrsV,'FaceColor','flat','LineStyle','-','EdgeColor','interp','linewidth',1);
        axis equal;     hold on;
    
        % Element stresses
        elemstrsV = zeros(NelB,1);
        nodalstrsV = zeros(NnodesB,1); 
        nodalcount = zeros(NnodesB,1); % For averaging the stresses
    
        for iel = 1:NelB
            elnodes = elemsB(iel).conn;
            nodexyz = nodesB(elnodes,:);        
            elmatnum = elemsB(iel).matnum;
            if ~(strcmp(elemsB(iel).typ,'B3') || strcmp(elemsB(iel).typ,'B3FP'))
                [Dmat,rho] = TwoDFEgetDmat(materials, elmatnum);
            else
                E = materials(elmatnum).E;
                I = materials(elmatnum).I;
                A = materials(elmatnum).A;
                rho = materials(elmatnum).rho;
                ytop = materials(elmatnum).ytop;
                ybot = materials(elmatnum).ybot;
                Qcen = materials(elmatnum).Qcen;
                b = materials(elmatnum).b;
            end
            eldofs = [3*elnodes-2; 3*elnodes-1; 3*elnodes];
            eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
        
            % Get the element mass & stiffness matrix for the current element
            if strcmp(elemsB(iel).typ,'B3')
                [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3elempost(dtotalB(eldofs), nodexyz, E, I, ytop, ybot, Qcen, b);
            elseif strcmp(elemsB(iel).typ,'B3FP')
                [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3FPelempost(dtotalB(eldofs), nodexyz, E, I, ytop, ybot, Qcen, b);
            end
            elemstrsV(iel,:) = mean(strsV_cen);
            nodalstrsV(elnodes,:) = nodalstrsV(elnodes,:) + strsV_cen;
            nodalcount(elnodes) = nodalcount(elnodes)+1;
        end
        nodalstrsV = nodalstrsV./nodalcount;
    
        patch('Vertices',nodesB_new,'Faces',patchfacesB, ...
        'FaceVertexCData',nodalstrsV,'FaceColor','flat','LineStyle','-','EdgeColor','interp','linewidth',1);
        axis equal;     hold on;
        
        
        cb = colorbar();
        title(strcat('$t = ',num2str(t_inst), '$ sec'));
        xlim([xmin xmax]); ylim([ymin ymax]);
        set(gca,'FontName','TimesNewRoman','FontSize',20);
        xlabel('(m)','Interpreter','latex','fontsize',20,'fontname','timesnewroman');
        ylabel('(m)','Interpreter','latex','fontsize',20,'fontname','timesnewroman');
        ylabel(cb,'Von Mises stress (Pa)','FontSize',20,'Rotation',270)
        
        dim = [0.12, 0.15, 0.1, 0.1];
        annotation('textbox',dim,'String',strcat('Magnification factor: ',num2str(magamp)),'FitBoxToText','on','FontSize',15,'EdgeColor','none')
    
    
    
        drawnow;
    
        if save_opt && (any(indx==save_plot_ind) || isempty(save_plot_ind))
            ctplot = ctplot+1;
            filename = strcat(Load_file{1},'_indx',num2str(indx,'%7.8d'));
            savefig(strcat('Contour_fig/',filename,'.fig')); saveas(gca,strcat('Contour_png/',filename,'.png'))
        end
    end
end

