% plot stress
clc; clear all; close all;
addpath('../../../Time_Stepping');
addpath('../../../TwoDcode');

set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

scrsz = [80 80 1050 450];
fig1=figure('Position',scrsz,'color','white');


save_opt = 1;
save_plot_ind = [1:10:10000];
magamp = 5e1; % magnitude of displacement amplification

load("Make_MK/FE2dB3-NineStory-geometry_info.mat")
load("Make_MK/FE2dB3-Beam-INP.mat");

xmin = min(nodes(:,1)); xmax = max(nodes(:,1));
ymin = min(nodes(:,2)); ymax = max(nodes(:,2));
xmin = xmin - (xmax-xmin)*0.2; xmax = xmax + (xmax-xmin)*0.2;
ymin = ymin - (ymax-ymin)*0.2; ymax = ymax + (ymax-ymin)*0.2;

folername = 'Results_DataSet1_Network1_SAV0_Noise0_AlgML';
gain = 0.4;
%%
c = 4;
switch c
    case 1 % ref
        load(ref1file);
        d_ref_1 = gain*d_ref; v_ref_1 = gain*v_ref; a_ref_1 = gain*a_ref;
        time_dt = time_ref;
        d_history = d_ref_1;
        dt = time_dt(2);
    case 2 % d_UTS
        load(strcat('UTS_sol_Elcentro_TI_GS4_scheme.mat'));
        time_dt = time_ref;
        d_history = d_ref;
        dt = time_dt(2);
    case 3 % da_history;  db_history;
        load(strcat(folername,'/NineStory_largedof_Network1_20250515_082610_Data_MTS_VC'));
        time_dta = time_dta;
        dt = time_dta(2);
        mAB = round(time_dta(2)/time_dtb(2));
    case 4 % da_history_NN;  db_history_NN;
        load(strcat(folername,'/NineStory_largedof_Network1_20250515_082610_Data_MLMTS'));
        time_dta = time_dta_NN;
        time_dtb = time_dtb_NN;
        da_history = da_history_NN;
        db_history = db_history_NN;
        dt = time_dta(2);
        mAB = round(time_dta(2)/time_dtb(2));
end
%%
if c == 1 || c == 2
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
        filename = strcat('NineStory_largedof_c',num2str(c),'_dt',num2str(dt),'_indx',num2str(indx,'%7.8d'));
        savefig(strcat('Contour_fig/',filename,'.fig')); saveas(gca,strcat('Contour_png/',filename,'.png'))
    end    

end

end


%%
if c == 3 || c == 4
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
        filename = strcat('NineStory_largedof_c',num2str(c),'_dta',num2str(dt),'_indx',num2str(indx,'%7.8d'));
        savefig(strcat('Contour_fig/',filename,'.fig')); saveas(gca,strcat('Contour_png/',filename,'.png'))
    end    

end

end