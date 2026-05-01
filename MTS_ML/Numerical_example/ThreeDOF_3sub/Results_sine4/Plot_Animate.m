% plot stress
clc; clear all; close all;


Load_file = 'Sol_ML_MTS_L_order_3sub_Network_LSTM.mat';
load(Load_file);

save_dt = 0.1; % time steps for plot
magamp = 5; % magnitude of displacement amplification
scrsz = [80 80 1050 200]; % size of window for plotting
save_opt = 1; % save or not
T = time_dta_NN(end);
T = 10;
%%
% Create instances of two springs
sprC = Spring(0.05, 6*5); % 1st input: radius, 2nd input: number of coils
sprB = Spring(0.05, 4*5);
sprA = Spring(0.05, 2*5);

%% Plot
fig1=figure('Position',scrsz,'color','white');

% Initialize figure
pt_fig = plot(0, '.', 'MarkerSize', 30);
hold on
axis equal
sprC_fig = plot(0, 'k', 'LineWidth', 1);
sprB_fig = plot(0, 'k', 'LineWidth', 1);
sprA_fig = plot(0, 'k', 'LineWidth', 1);


mAB = time_dta_NN(2)/time_dtb_NN(2);
mAC = time_dta_NN(2)/time_dtc_NN(2);
save_num_t = floor(T/save_dt);
time_dt_save = (0:save_num_t)*save_dt;

[~, closestIndex] = min(abs(time_dta_NN - time_dt_save));
save_plot_ind = unique(closestIndex);

ctplot = 0;
for indx = 1:1:find(time_dta_NN==T)
    t_inst = time_dta_NN(indx);

    % Update points
    pt1_C = [0, 0];
    pt2_C = [1+magamp*dc_history_NN((indx-1)*mAC+1), 0];
    pt1_B = [1+magamp*db_history_NN((indx-1)*mAB+1,1), 0];
    pt2_B = [2+magamp*db_history_NN((indx-1)*mAB+1,2), 0];
    pt1_A = [2+magamp*da_history_NN(indx,1), 0];
    pt2_A = [3+magamp*da_history_NN(indx,2), 0];
    
    % Update springs
    [sprC_x, sprC_y] = sprC.getSpr(pt1_C, pt2_C);
    [sprB_x, sprB_y] = sprB.getSpr(pt1_B, pt2_B);
    [sprA_x, sprA_y] = sprA.getSpr(pt1_A, pt2_A);
    
    % Update points plotting
    set(pt_fig, 'XData', [pt1_C(1), pt2_C(1), pt1_B(1), pt2_C(1), pt1_A(1), pt2_A(1)], ...
                'YData', [pt1_C(2), pt2_C(2), pt1_B(2), pt2_C(2), pt1_A(2), pt2_A(2)]);
    
    % Update springs plotting
    set(sprC_fig, 'XData', sprC_x, 'YData', sprC_y);
    set(sprB_fig, 'XData', sprB_x, 'YData', sprB_y);
    set(sprA_fig, 'XData', sprA_x, 'YData', sprA_y);
    
    % title(strcat('$t = ',num2str(t_inst), '$ sec'));

    set(gca,'FontName','TimesNewRoman','FontSize',20);
    ylim([-0.7 0.7]); xlim([0 3.5])
    set(gca,'xtick',[],'ytick',[])

    drawnow;

    if save_opt && (any(indx==save_plot_ind) || isempty(save_plot_ind))
        ctplot = ctplot+1;
        filename = strcat(Load_file,'_indx',num2str(indx,'%7.8d'));
        savefig(strcat('Ani_fig/',filename,'.fig')); saveas(gca,strcat('Ani_png/',filename,'.png'))
    end
end
