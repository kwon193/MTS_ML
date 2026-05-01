%% Post-computation : plot displacements & stresses
% input: time_ref / d_ref 
% Geometry: Nnodes / nodes / doffree / Nel / patchfaces / elems / materials
clear all; close all; clc;
run('../etc/addingpath.m')

load('Make_MK/FE2dB3-Dynamic_RE_Structure1-remove-INP-geometry_info.mat');

load('reference_sol_Elcentro_TI_GS4_scheme.mat');
time_history = time_ref;
d_history = d_ref;
plot_freq = 200;
Magnification = 1;
save_opt = 0;

plot_freq = 15/1e-4;
Magnification = 1000;
    
savefoldername = 'Results_strs/';

%%
figstrs = figure('position',[1  49 1536 740]); figstrsV = figure('position',[1  49 1536 740]);
num_t = length(time_history);
for step = 2:num_t
    if mod(step-1,plot_freq)==0 || step==num_t
        figure(figstrs); if exist('hS'); delete(hS); end
        figure(figstrsV); if exist('hV'); delete(hV); end

        d = d_history(step,:)';
        dall = zeros(1,3*Nnodes); dall(doffree) = d;
        nodes_x = nodes(:,1); nodes_y = nodes(:,2);
        x_order = find(mod(doffree,3)==1); y_order = find(mod(doffree,3)==2);
        x_doffree = doffree(x_order); y_doffree = doffree(y_order);
        nodes_x((x_doffree+2)/3) = nodes_x((x_doffree+2)/3) + Magnification*d(x_order);
        nodes_y((y_doffree+1)/3) = nodes_y((y_doffree+1)/3) + Magnification*d(y_order);
        newnodes = [nodes_x, nodes_y];

        figure(figstrs); subplot(1,3,1); cla; subplot(1,3,2); cla; subplot(1,3,3); cla;
        figure(figstrsV); cla;          
        % Element stresses
        elemstrs = zeros(Nel,3);
        nodalstrs = zeros(Nnodes,3); 
        elemstrsV = zeros(Nel,1);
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
            if matches(elems(iel).typ,'B3')
                [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3elempost(dall(eldofs), nodexyz, E, I, ytop, ybot, Qcen, b);
            elseif matches(elems(iel).typ,'B3FP')
                [strs,strsV,strs_top,strsV_top,strs_cen,strsV_cen,strs_bot,strsV_bot] = TwoDB3FPelempost(dall(eldofs), nodexyz, E, I, ytop, ybot, Qcen, b);
            end
            elemstrs(iel,:) = mean(strs);
            elemstrsV(iel,:) = mean(strsV);
            nodalstrs(elnodes,:) = nodalstrs(elnodes,:) + strs;
            nodalstrsV(elnodes,:) = nodalstrsV(elnodes,:) + strsV;
            nodalcount(elnodes) = nodalcount(elnodes)+1;
        end
        nodalstrs(:,1) = nodalstrs(:,1)./nodalcount; % Averaging the stresses
        nodalstrs(:,2) = nodalstrs(:,2)./nodalcount;
        nodalstrs(:,3) = nodalstrs(:,3)./nodalcount;
        nodalstrsV(:,1) = nodalstrsV(:,1)./nodalcount;
        
        % Plotting stresses WITH nodal averaging 
        figure(figstrs); 

        subplot(1,3,1); title('Stresses Sxx - Averaged'); axis equal; hold on;
        patch('Vertices',newnodes,'Faces',patchfaces, ...
            'FaceVertexCData',nodalstrs(:,1),'FaceColor','interp','EdgeColor','interp');
        colorbar;

        subplot(1,3,2); title('Stresses Syy - Averaged'); axis equal; hold on;
        patch('Vertices',newnodes,'Faces',patchfaces, ...
            'FaceVertexCData',nodalstrs(:,2),'FaceColor','interp','EdgeColor','interp');
        colorbar;

        subplot(1,3,3); title('Stresses Sxy - Averaged'); axis equal; hold on;
        patch('Vertices',newnodes,'Faces',patchfaces, ...
            'FaceVertexCData',nodalstrs(:,3),'FaceColor','interp','EdgeColor','interp');
        colorbar;

        figure(figstrsV); title('Stresses Sv - Averaged'); axis equal; hold on;
        patch('Vertices',newnodes,'Faces',patchfaces, ...
            'FaceVertexCData',nodalstrsV,'FaceColor','interp','EdgeColor','interp');
        colorbar;

        figure(figstrs); 
        hS = annotation('textbox',[.1,.9,.1,.1],'string',strcat('t = ',num2str(time_history(step))),'FitBoxToText','on','fontsize',15);
        figure(figstrsV); 
        hV = annotation('textbox',[.1,.9,.1,.1],'string',strcat('t = ',num2str(time_history(step))),'FitBoxToText','on','fontsize',15);
        drawnow;
        
        if save_opt
            figure(figstrs);
            saveas(gcf,strcat(savefoldername,'Stress_',num2str(step,'%6.6d'),'.png'));
            saveas(gcf,strcat(savefoldername,'Stress_',num2str(step,'%6.6d'),'.fig'));
            figure(figstrsV);
            saveas(gcf,strcat(savefoldername,'StressV_',num2str(step,'%6.6d'),'.png'));
            saveas(gcf,strcat(savefoldername,'StressV_',num2str(step,'%6.6d'),'.fig'));
        end 
        pause;
    end
end

% colormap jet
% caxis([0 3e-4])