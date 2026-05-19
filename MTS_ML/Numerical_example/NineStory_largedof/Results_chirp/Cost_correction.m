clear all; clc;
load('../Results_Elcentro/Sol_ML_MTS_L_order.mat','ElapsedTime_NN')
ElapsedTime_NN_o = ElapsedTime_NN;
clear ElapsedTime_NN;
load('../Results_Elcentro/Sol_ML_MTS_L_order_laptop.mat','ElapsedTime_NN')
ElapsedTime_NN_n = ElapsedTime_NN;
clear ElapsedTime_NN;

load('Sol_ML_MTS_L_order_m10.mat')
ElapsedTime_NN.MTS_NN = ElapsedTime_NN.MTS_NN * ElapsedTime_NN_o.MTS_NN / ElapsedTime_NN_n.MTS_NN;
ElapsedTime_NN.Time_ini_A = ElapsedTime_NN.Time_ini_A * ElapsedTime_NN_o.Time_ini_A / ElapsedTime_NN_n.Time_ini_A;
ElapsedTime_NN.Time_ini_B = ElapsedTime_NN.Time_ini_B * ElapsedTime_NN_o.Time_ini_B / ElapsedTime_NN_n.Time_ini_B;
ElapsedTime_NN.A = ElapsedTime_NN.A * ElapsedTime_NN_o.A / ElapsedTime_NN_n.A;
ElapsedTime_NN.B = ElapsedTime_NN.B * ElapsedTime_NN_o.B / ElapsedTime_NN_n.B;
ElapsedTime_NN.B_NN = ElapsedTime_NN.B_NN * ElapsedTime_NN_o.B_NN / ElapsedTime_NN_n.B_NN;

ElapsedTime_NN.MTS_ini = ElapsedTime_NN.Time_ini_A + ElapsedTime_NN.Time_ini_B;
ElapsedTime_NN.MTS = ElapsedTime_NN.A + ElapsedTime_NN.B;
ElapsedTime_NN.Total = ElapsedTime_NN.MTS_NN + ElapsedTime_NN.MTS_ini + ElapsedTime_NN.MTS;
clear ans
clear ElapsedTime_NN_n;
clear ElapsedTime_NN_o;

%%
clear all; clc;
load('../Results_Elcentro/Sol_TR.mat','ElapsedTime')
ElapsedTime_o = ElapsedTime;
clear ElapsedTime;
load('../Results_Elcentro/Sol_TR_laptop.mat','ElapsedTime')
ElapsedTime_n = ElapsedTime;
clear ElapsedTime;

load('Sol_TR.mat')
ElapsedTime.Time_ini = ElapsedTime.Time_ini * ElapsedTime_o.Time_ini / ElapsedTime_n.Time_ini;
ElapsedTime.Time = ElapsedTime.Time * ElapsedTime_o.Time / ElapsedTime_n.Time;
ElapsedTime.Total = ElapsedTime.Time_ini + ElapsedTime.Time;
clear ans
clear ElapsedTime_n;
clear ElapsedTime_o;

%%
clear all; clc;
load('../Results_Elcentro/Sol_TR.mat','ElapsedTime')
ElapsedTime_o = ElapsedTime;
clear ElapsedTime;
load('../Results_Elcentro/Sol_TR_laptop.mat','ElapsedTime')
ElapsedTime_n = ElapsedTime;
clear ElapsedTime;

load('Sol_TR_ref.mat')
ElapsedTime_ref.Time_ini = ElapsedTime_ref.Time_ini * ElapsedTime_o.Time_ini / ElapsedTime_n.Time_ini;
ElapsedTime_ref.Time = ElapsedTime_ref.Time * ElapsedTime_o.Time / ElapsedTime_n.Time;
ElapsedTime_ref.Total = ElapsedTime_ref.Time_ini + ElapsedTime_ref.Time;
clear ans
clear ElapsedTime_n;
clear ElapsedTime_o;

%%
clear all; clc;
load('../Results_Elcentro/Sol_VC-TR.mat','ElapsedTime')
ElapsedTime_o = ElapsedTime;
clear ElapsedTime;
load('../Results_Elcentro/Sol_VC-TR_laptop.mat','ElapsedTime')
ElapsedTime_n = ElapsedTime;
clear ElapsedTime;

load('Sol_VC-TR_m10.mat')

ElapsedTime.Time_ini_A = ElapsedTime.Time_ini_A * ElapsedTime_o.Time_ini_A / ElapsedTime_n.Time_ini_A;
ElapsedTime.Time_ini_B = ElapsedTime.Time_ini_B * ElapsedTime_o.Time_ini_B / ElapsedTime_n.Time_ini_B;
ElapsedTime.kron_ini = ElapsedTime.kron_ini * ElapsedTime_o.kron_ini / ElapsedTime_n.kron_ini;
ElapsedTime.MTS_2step_A = ElapsedTime.MTS_2step_A * ElapsedTime_o.MTS_2step_A / ElapsedTime_n.MTS_2step_A;
ElapsedTime.MTS_2step_B = ElapsedTime.MTS_2step_B * ElapsedTime_o.MTS_2step_B / ElapsedTime_n.MTS_2step_B;
ElapsedTime.MTS_2step_Hmat = ElapsedTime.MTS_2step_Hmat * ElapsedTime_o.MTS_2step_Hmat / ElapsedTime_n.MTS_2step_Hmat;
ElapsedTime.MTS_1step_A = ElapsedTime.MTS_1step_A * ElapsedTime_o.MTS_1step_A / ElapsedTime_n.MTS_1step_A;
ElapsedTime.MTS_1step_B = ElapsedTime.MTS_1step_B * ElapsedTime_o.MTS_1step_B / ElapsedTime_n.MTS_1step_B;
ElapsedTime.MTS_3step = ElapsedTime.MTS_3step * ElapsedTime_o.MTS_3step / ElapsedTime_n.MTS_3step;
ElapsedTime.MTS_4step_A = ElapsedTime.MTS_4step_A * ElapsedTime_o.MTS_4step_A / ElapsedTime_n.MTS_4step_A;
ElapsedTime.MTS_4step_B = ElapsedTime.MTS_4step_B * ElapsedTime_o.MTS_4step_B / ElapsedTime_n.MTS_4step_B;

ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B + ElapsedTime.kron_ini;
ElapsedTime.MTS_1step = ElapsedTime.MTS_1step_A + ElapsedTime.MTS_1step_B;
ElapsedTime.MTS_2step = ElapsedTime.MTS_2step_A + ElapsedTime.MTS_2step_B + ElapsedTime.MTS_2step_Hmat;
ElapsedTime.MTS_4step = ElapsedTime.MTS_4step_A + ElapsedTime.MTS_4step_B;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS_1step + ElapsedTime.MTS_2step + ElapsedTime.MTS_3step + ElapsedTime.MTS_4step;
clear ans
clear ElapsedTime_n;
clear ElapsedTime_o;

%%
clear all; clc;
load('../Results_Elcentro/Sol_VC-TR.mat','ElapsedTime')
ElapsedTime_o = ElapsedTime;
clear ElapsedTime;
load('../Results_Elcentro/Sol_VC-TR_laptop.mat','ElapsedTime')
ElapsedTime_n = ElapsedTime;
clear ElapsedTime;

load('Sol_VC-TR_ref.mat')

ElapsedTime_ref.Time_ini_A = ElapsedTime_ref.Time_ini_A * ElapsedTime_o.Time_ini_A / ElapsedTime_n.Time_ini_A;
ElapsedTime_ref.Time_ini_B = ElapsedTime_ref.Time_ini_B * ElapsedTime_o.Time_ini_B / ElapsedTime_n.Time_ini_B;
ElapsedTime_ref.kron_ini = ElapsedTime_ref.kron_ini * ElapsedTime_o.kron_ini / ElapsedTime_n.kron_ini;
ElapsedTime_ref.MTS_2step_A = ElapsedTime_ref.MTS_2step_A * ElapsedTime_o.MTS_2step_A / ElapsedTime_n.MTS_2step_A;
ElapsedTime_ref.MTS_2step_B = ElapsedTime_ref.MTS_2step_B * ElapsedTime_o.MTS_2step_B / ElapsedTime_n.MTS_2step_B;
ElapsedTime_ref.MTS_2step_Hmat = ElapsedTime_ref.MTS_2step_Hmat * ElapsedTime_o.MTS_2step_Hmat / ElapsedTime_n.MTS_2step_Hmat;
ElapsedTime_ref.MTS_1step_A = ElapsedTime_ref.MTS_1step_A * ElapsedTime_o.MTS_1step_A / ElapsedTime_n.MTS_1step_A;
ElapsedTime_ref.MTS_1step_B = ElapsedTime_ref.MTS_1step_B * ElapsedTime_o.MTS_1step_B / ElapsedTime_n.MTS_1step_B;
ElapsedTime_ref.MTS_3step = ElapsedTime_ref.MTS_3step * ElapsedTime_o.MTS_3step / ElapsedTime_n.MTS_3step;
ElapsedTime_ref.MTS_4step_A = ElapsedTime_ref.MTS_4step_A * ElapsedTime_o.MTS_4step_A / ElapsedTime_n.MTS_4step_A;
ElapsedTime_ref.MTS_4step_B = ElapsedTime_ref.MTS_4step_B * ElapsedTime_o.MTS_4step_B / ElapsedTime_n.MTS_4step_B;

ElapsedTime_ref.MTS_ini = ElapsedTime_ref.Time_ini_A + ElapsedTime_ref.Time_ini_B + ElapsedTime_ref.kron_ini;
ElapsedTime_ref.MTS_1step = ElapsedTime_ref.MTS_1step_A + ElapsedTime_ref.MTS_1step_B;
ElapsedTime_ref.MTS_2step = ElapsedTime_ref.MTS_2step_A + ElapsedTime_ref.MTS_2step_B + ElapsedTime_ref.MTS_2step_Hmat;
ElapsedTime_ref.MTS_4step = ElapsedTime_ref.MTS_4step_A + ElapsedTime_ref.MTS_4step_B;
ElapsedTime_ref.Total = ElapsedTime_ref.MTS_ini + ElapsedTime_ref.MTS_1step + ElapsedTime_ref.MTS_2step + ElapsedTime_ref.MTS_3step + ElapsedTime_ref.MTS_4step;
clear ans
clear ElapsedTime_n;
clear ElapsedTime_o;
%%
clear all; clc;
load('../Results_Elcentro/Sol_VCDC-TR.mat','ElapsedTime')
ElapsedTime_o = ElapsedTime;
clear ElapsedTime;
load('../Results_Elcentro/Sol_VCDC-TR_laptop.mat','ElapsedTime')
ElapsedTime_n = ElapsedTime;
clear ElapsedTime;

load('Sol_VCDC-TR_m10.mat')

ElapsedTime.Time_ini_A = ElapsedTime.Time_ini_A * ElapsedTime_o.Time_ini_A / ElapsedTime_n.Time_ini_A;
ElapsedTime.Time_ini_B = ElapsedTime.Time_ini_B * ElapsedTime_o.Time_ini_B / ElapsedTime_n.Time_ini_B;
ElapsedTime.kron_ini = ElapsedTime.kron_ini * ElapsedTime_o.kron_ini / ElapsedTime_n.kron_ini;
ElapsedTime.SAV_ini = ElapsedTime.SAV_ini * ElapsedTime_o.SAV_ini / ElapsedTime_n.SAV_ini;
ElapsedTime.MTS_2step_A = ElapsedTime.MTS_2step_A * ElapsedTime_o.MTS_2step_A / ElapsedTime_n.MTS_2step_A;
ElapsedTime.MTS_2step_B = ElapsedTime.MTS_2step_B * ElapsedTime_o.MTS_2step_B / ElapsedTime_n.MTS_2step_B;
ElapsedTime.MTS_2step_Hmat = ElapsedTime.MTS_2step_Hmat * ElapsedTime_o.MTS_2step_Hmat / ElapsedTime_n.MTS_2step_Hmat;
ElapsedTime.MTS_1step_A = ElapsedTime.MTS_1step_A * ElapsedTime_o.MTS_1step_A / ElapsedTime_n.MTS_1step_A;
ElapsedTime.MTS_1step_B = ElapsedTime.MTS_1step_B * ElapsedTime_o.MTS_1step_B / ElapsedTime_n.MTS_1step_B;
ElapsedTime.MTS_3step = ElapsedTime.MTS_3step * ElapsedTime_o.MTS_3step / ElapsedTime_n.MTS_3step;
ElapsedTime.MTS_4step_A = ElapsedTime.MTS_4step_A * ElapsedTime_o.MTS_4step_A / ElapsedTime_n.MTS_4step_A;
ElapsedTime.MTS_4step_B = ElapsedTime.MTS_4step_B * ElapsedTime_o.MTS_4step_B / ElapsedTime_n.MTS_4step_B;
ElapsedTime.SAV = ElapsedTime.SAV * ElapsedTime_o.SAV / ElapsedTime_n.SAV;

ElapsedTime.MTS_ini = ElapsedTime.Time_ini_A + ElapsedTime.Time_ini_B + ElapsedTime.kron_ini + ElapsedTime.SAV_ini;
ElapsedTime.MTS_1step = ElapsedTime.MTS_1step_A + ElapsedTime.MTS_1step_B;
ElapsedTime.MTS_2step = ElapsedTime.MTS_2step_A + ElapsedTime.MTS_2step_B + ElapsedTime.MTS_2step_Hmat;
ElapsedTime.MTS_4step = ElapsedTime.MTS_4step_A + ElapsedTime.MTS_4step_B;
ElapsedTime.Total = ElapsedTime.MTS_ini + ElapsedTime.MTS_1step + ElapsedTime.MTS_2step + ElapsedTime.MTS_3step + ElapsedTime.MTS_4step + ElapsedTime.SAV;
clear ans
clear ElapsedTime_n;
clear ElapsedTime_o;