set(gcf,'position',[31 31 1000 600]);
hLegend = findobj(gcf, 'Type', 'Legend');
hLegend.EdgeColor = 'none';
hLegend.Color = 'none';

hLegend.String{1} = 'Reference ($\Delta t^{(1)}=\Delta t^{(2)}=1/600$ sec)';
hLegend.String{2} = 'MTS$\qquad$ ($\Delta t^{(1)}=6\Delta t^{(2)}=1/10$ sec)';
hLegend.String{3} = 'ML-MTS ($\Delta t^{(1)}=6\Delta t^{(2)}=1/10$ sec)';
ylabel('Lagrange multiplier (N)')
ylabel('Lagrange multiplier (N-m)')
xlabel('Time (sec)')

hLine = findobj(gcf, 'Type', 'Line');

hLine(end).LineWidth = 1.2;
hLine(end-1).LineWidth = 1.2;
hLine(end-2).LineWidth = 1.2;
% hLine(end).DisplayName = 'Reference';