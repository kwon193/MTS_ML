% MM STS convergence test
clc; clear all; close all;

Sys
T = 0.1;
Initialization_MTS

dta = 2e-4; mAB = 1;
dta_ref = 1e-4;mAB_ref = 1;

T = 6;
dta = 1/200; mAB = 1;
dta_ref = 2e-3;mAB_ref = 1;

Select_MTS


Select_MTS_ref

%%
ind = 1;
plot(time_dta,da_history(:,ind),'r-',time_dta_ref,da_history_ref(:,ind),'b:')
legend(strcat('dta=',num2str(dta)),strcat('dta_ref=',num2str(dta_ref)))