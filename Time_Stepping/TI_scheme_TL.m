function [time_dt,d_history,v_history,a_history,ElapsedTime,Niter] = ...
            TI_scheme_TL(TI_type, Para,dt,T, ... % Type / parameters / time step size / total time
            M,damping_opt,doffree,ncoord,ndof,nodes,Nel,Nnodes,elems,materials, ... % Matrix
            nodloads, ...% Force function
            d0,v0,a0,f0, ... % initial conditions
            bcs, ... % Boundary conditions
            Nset_Save_d,Nset_Save_v,Nset_Save_a,solve_opt, save_freq, ...
            show_opt,plot_opt,Magnification,plot_freq,patchfaces,save_opt,savefoldername) % save data
%% Encompass GS4 w/ geometric nonlinear using total Lagrangian formulation
% S.B. Kwon (04/27/25)
% solve_opt: 0-LU / 0.5-LUP / 1-backslash / 2-preconditioned conjugate gradient / 3-inverse matrix
TOL = 1e-12; MAXIT = 100;
MAXIT_NL = 100; TOL_rel_NL = 1e-4; TOL_abs_NL = 1e-8;

if nargin < 24; save_freq = 1; end
if nargin < 25; show_opt = 0; end
if nargin < 26; plot_opt = 0; end
if nargin < 27; Magnification = 1; end
if nargin < 28; plot_freq = 1; end
if nargin < 29; patchfaces = NaN; end
if nargin < 30; save_opt = 0; end


if ~isfield(Para,'show_sub_stage_opt'); Para.show_sub_stage_opt = 0; end % 1: show / 0: off

if plot_opt; figstrs = figure('position',[1  49 1536 740]); figstrsV = figure('position',[1  49 1536 740]); end

% Size of matrix
n = size(M,1);

% Time step	
num_t=round(T/dt);

if Para.show_sub_stage_opt == 0
    time_dt = (0:save_freq:num_t)'*dt;
else
    time_dt = [0; reshape((((save_freq:save_freq:num_t)'*dt-dt)+Para.g*dt)',[],1)];
end

% Initial matrix (Save data)
d_history = zeros(length(time_dt),length(Nset_Save_d));
v_history = zeros(length(time_dt),length(Nset_Save_v));
a_history = zeros(length(time_dt),length(Nset_Save_a));

cnt = 1;
d_history(cnt,:) = d0(Nset_Save_d);
v_history(cnt,:) = v0(Nset_Save_v);
a_history(cnt,:) = a0(Nset_Save_a);

% initial condition
d=d0; v=v0; a=a0; f=f0;

switch TI_type
    case {'GS4_scheme'}
        if abs(Para.W3L3)<1e-7 && (abs(Para.W2L5)<1e-7 || damping_opt==0)
            NL_ini_opt = 0;
        else
            NL_ini_opt = 1;
        end
    case {'Krenk_scheme'}
        if abs(Para.alpha+1)<1e-7 && damping_opt==0
            NL_ini_opt = 0;
        else
            NL_ini_opt = 1;
        end
    case {'NohBathe_scheme'}
        NL_ini_opt = 0;
    otherwise % include {'b1b2Bathe_scheme','rhoBathe_scheme'}
        NL_ini_opt = 1;
end
if NL_ini_opt
    [Para, Fvalue, ElapsedTime.Time_ini] = ...
            feval(strcat(TI_type,'_NL_ini'),Para,dt,n); % parameters / time step size
    Mat = [];
else
    [Mat, Para, ~, ElapsedTime.Time_ini] = ...
            feval(strcat(TI_type,'_ini'),Para,dt, ... % parameters / time step size
            M(doffree,doffree),0,0, ...
            solve_opt);
    Fvalue = sparse(Para.p*size(M,1),1);
end


%%
ElapsedTime.Time = 0;
Niter = zeros(num_t,1); % nonlienar iteration
for step=1:num_t
    if show_opt; fprintf('*Step: %d\n',step); end
    [d,v,a,f,Time_loop,Niter(step),d_int,v_int,a_int] = ...
            feval(strcat(TI_type,'_NL_loop'),Para,dt, ... % parameters / time step size
            Mat, ... % Matrix
            M,doffree,ncoord,ndof,nodes,Nel,Nnodes,elems,materials, ... % Matrix
            nodloads, ...% Force function
            Fvalue,...%Force value
            bcs, ... % Boundary conditions
            d,v,a,f,step, ... % current state
            solve_opt, show_opt, MAXIT_NL, TOL_rel_NL, TOL_abs_NL, TOL, MAXIT);
    if Para.show_sub_stage_opt == 1
        d_allall = reshape([d_int; d],[n,Para.p]);
        v_allall = reshape([v_int; v],[n,Para.p]);
        a_allall = reshape([a_int; a],[n,Para.p]);
    end

    % Save the data   
    if mod(step,save_freq)==0
        cnt = cnt + 1;            
        if Para.show_sub_stage_opt == 0
            d_history(cnt,:) = d(Nset_Save_d);
            v_history(cnt,:) = v(Nset_Save_v);
            a_history(cnt,:) = a(Nset_Save_a);
        else
            for j = 1:Para.p
                posind = (cnt-2)*Para.p + 1 + j;
                d_history(posind,:) = d_allall(Nset_Save_d,j);
                v_history(posind,:) = v_allall(Nset_Save_v,j);
                a_history(posind,:) = a_allall(Nset_Save_a,j);
            end
        end
    end
    ElapsedTime.Time = ElapsedTime.Time + Time_loop;

    %% Post-computation : plot displacements & stresses
    if plot_opt; if mod(step,plot_freq)==0 || step==num_t
        figure(figstrs); if exist('hS'); delete(hS); end
        figure(figstrsV); if exist('hV'); delete(hV); end
        newnodes = nodes + Magnification*reshape(d,ncoord,Nnodes)';        
        if ncoord == 2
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
            %     [Dmat] = ThreeDFEgetDmat(materials, elmatnum);
                typ = materials(elmatnum).typ;
                E = materials(elmatnum).E;
                nu = materials(elmatnum).nu;
                eldofs = [2*elnodes-1 ; 2*elnodes];
                eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
                if matches(elems(iel).typ,'T3')
                    [strs, strsV] = TwoDT3elempostTL(nodexyz,nodexyz+reshape(d(eldofs),2,3)', typ, E, nu);
                elseif matches(elems(iel).typ,'Q4')
                    [strs, strsV] = TwoDQ4elempostTL(nodexyz,nodexyz+reshape(d(eldofs),2,4)', typ, E, nu);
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
                'FaceVertexCData',nodalstrs(:,1),'FaceColor','interp','EdgeColor','none');
            colorbar;

            subplot(1,3,2); title('Stresses Syy - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrs(:,2),'FaceColor','interp','EdgeColor','none');
            colorbar;

            subplot(1,3,3); title('Stresses Szz - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrs(:,3),'FaceColor','interp','EdgeColor','none');
            colorbar;

            figure(figstrsV); title('Stresses Sv - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrsV,'FaceColor','interp','EdgeColor','none');
            colorbar;

        elseif ncoord == 3
            figure(figstrs); 
            subplot(2,3,1); cla; subplot(2,3,2); cla; subplot(2,3,3); cla; 
            subplot(2,3,4); cla; subplot(2,3,5); cla; subplot(2,3,6); cla; 
            figure(figstrsV); cla;
            
            % Element stresses
            elemstrs = zeros(Nel,6);
            elemstrsV = zeros(Nel,1);
            nodalstrs = zeros(Nnodes,6); 
            nodalstrsV = zeros(Nnodes,1); 
            nodalcount = zeros(Nnodes,1); % For averaging the stresses
            for iel = 1:Nel
                elnodes = elems(iel).conn;
                nodexyz = nodes(elnodes,:);
                elmatnum = elems(iel).matnum;
            %     [Dmat] = ThreeDFEgetDmat(materials, elmatnum);
                typ = materials(elmatnum).typ;
                E = materials(elmatnum).E;
                nu = materials(elmatnum).nu;
                eldofs = [3*elnodes-2 ; 3*elnodes-1 ; 3*elnodes];
                eldofs = reshape(eldofs,1, size(eldofs,1)*size(eldofs,2));
                if matches(elems(iel).typ,'T4')
                    [strs, strsV] = ThreeDT4elempostTL(nodexyz,nodexyz+reshape(d(eldofs),3,4)', typ, E, nu);
                elseif matches(elems(iel).typ,'H8')
                    [strs, strsV] = ThreeDH8elempostTL(nodexyz,nodexyz+reshape(d(eldofs),3,8)', typ, E, nu);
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
            nodalstrs(:,4) = nodalstrs(:,4)./nodalcount;
            nodalstrs(:,5) = nodalstrs(:,5)./nodalcount;
            nodalstrs(:,6) = nodalstrs(:,6)./nodalcount;
            nodalstrsV(:,1) = nodalstrsV(:,1)./nodalcount;

            % Plotting stresses WITH nodal averaging 
            figure(figstrs); 
            subplot(2,3,1); title('Stresses Sxx - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrs(:,1),'FaceColor','interp','EdgeColor','none');
            colorbar; view(3);

            subplot(2,3,2); title('Stresses Syy - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrs(:,2),'FaceColor','interp','EdgeColor','none');
            colorbar; view(3);

            subplot(2,3,3); title('Stresses Szz - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrs(:,3),'FaceColor','interp','EdgeColor','none');
            colorbar; view(3);

            subplot(2,3,4); title('Stresses Sxy - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrs(:,4),'FaceColor','interp','EdgeColor','none');
            colorbar; view(3);

            subplot(2,3,5); title('Stresses Syz - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrs(:,5),'FaceColor','interp','EdgeColor','none');
            colorbar; view(3);

            subplot(2,3,6); title('Stresses Szx - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrs(:,6),'FaceColor','interp','EdgeColor','none');
            colorbar; view(3);

            figure(figstrsV); title('Stresses Sv - Averaged'); axis equal; hold on;
            patch('Vertices',newnodes,'Faces',patchfaces, ...
                'FaceVertexCData',nodalstrsV,'FaceColor','interp','EdgeColor','none');
            colorbar; view(3);
        end
        figure(figstrs); 
        hS = annotation('textbox',[.1,.9,.1,.1],'string',strcat('t = ',num2str(step*dt)),'FitBoxToText','on','fontsize',15);
        figure(figstrsV); 
        hV = annotation('textbox',[.1,.9,.1,.1],'string',strcat('t = ',num2str(step*dt)),'FitBoxToText','on','fontsize',15);
        drawnow;
        
        if save_opt
            figure(figstrs);
            saveas(gcf,strcat(savefoldername,'Stress_',num2str(step,'%6.6d'),'.png'));
            saveas(gcf,strcat(savefoldername,'Stress_',num2str(step,'%6.6d'),'.fig'));
            figure(figstrsV);
            saveas(gcf,strcat(savefoldername,'StressV_',num2str(step,'%6.6d'),'.png'));
            saveas(gcf,strcat(savefoldername,'StressV_',num2str(step,'%6.6d'),'.fig'));
        end        
    end; end
end
ElapsedTime.Total = ElapsedTime.Time_ini + ElapsedTime.Time;