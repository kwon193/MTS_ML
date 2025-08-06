% Plotting occurance of training set

figure('Name','histogram')
Numinput = size(x_Train,2);
Numoutput = size(L_Train,2);
Numtotal = Numinput + Numoutput;
Numsubploty = floor(sqrt(Numtotal));
Numsubplotx = ceil(Numtotal/Numsubploty);            
for ind = 1:Numinput
    subplot(Numsubplotx,Numsubploty,ind);
    histogram(x_Train(:,ind));
    xlabel(strcat('Input(',num2str(ind),')')); ylabel('Occurance');
end
for ind = 1:Numoutput
    subplot(Numsubplotx,Numsubploty,Numinput+ind);
    histogram(L_Train(:,ind));
    xlabel(strcat('Output(',num2str(ind),')')); ylabel('Occurance');
end