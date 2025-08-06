% Plotting occurance of training set

figure('Name','histogram')
Numinput = size(x_Train,1);
Numoutput_real = size(L_real_Train,1)*size(L_real_Train,2);
Numoutput_imag = size(L_imag_Train,1)*size(L_imag_Train,2);
Numtotal = Numinput + Numoutput_real + Numoutput_imag;
Numsubploty = floor(sqrt(Numtotal));
Numsubplotx = ceil(Numtotal/Numsubploty);            
for ind = 1:Numinput
    subplot(Numsubplotx,Numsubploty,ind);
    histogram(x_Train(ind,:));
    xlabel(strcat('Input(',num2str(ind),')')); ylabel('Occurance');
end
ct = 0;
for ind = 1:size(L_real_Train,1)
    for jnd = 1:size(L_real_Train,2)
        ct = ct + 1;
        subplot(Numsubplotx,Numsubploty,Numinput+ind+ct);
        histogram(L_real_Train(ind,jnd,:));
        xlabel(strcat('Output_real(',num2str(ind),',',num2str(jnd),')')); ylabel('Occurance');
    end
end
ct2 = 0;
for ind = 1:size(L_imag_Train,1)
    for jnd = 1:size(L_imag_Train,2)
        ct2 = ct2 + 1;
        subplot(Numsubplotx,Numsubploty,Numinput+ind+ct+ct2);
        histogram(L_imag_Train(ind,jnd,:));
        xlabel(strcat('Output_imag(',num2str(ind),',',num2str(jnd),')')); ylabel('Occurance');
    end
end