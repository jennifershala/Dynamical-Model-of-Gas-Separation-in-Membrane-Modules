function [nR,nP] = flowCalculator_co(xR, xP, feed, conditions)

[compartments, time_steps] = size(xR);

nR = zeros(compartments,time_steps);
nP = zeros(compartments,time_steps);

% Expected input is a struct.
nR_F = feed.nR;
nP_F = feed.nP;

R = 8.314; % ideal gas constant
T = conditions.T; % Kelvin
L = 0.5; % fiber length [m]
Nf = 20000; % number of fibres
D = 0.1; % inner diameter of membrane module [m]
Di = 200*1e-6; % inner diameter of tube [m]
Do = 400*1e-6; % outer diameter of tube [m]
pR = conditions.pR; % pressure, retentate [Pa]
pP = conditions.pP; % pressure, permeate [Pa]
P_co2 = 1.48673*1e-8; % permeance co2 [mol/m2.Pa.s]
P_ch4 = 5.0897*1e-10; % permeance ch4 [mol/m2.Pa.s]

% calculating area 
A = (Nf*pi*Do*L)/compartments;


for j=1:time_steps

    nR_in = nR_F/nR_F;
    nP_in = nP_F/nR_F;

    for i=1:compartments
        J_co2 = P_co2*A*(pR*xR(i,j) - pP*xP(i,j))/nR_F; % made dimensionless
        J_ch4 = P_ch4*A*(pR*(1-xR(i,j)) - pP*(1-xP(i,j)))/nR_F; % ="=
        J_tot = J_co2 + J_ch4;

        nR_out = nR_in - J_tot; % dimensionless
        nP_out = nP_in + J_tot;

        nR(i,j) = nR_out;
        nP(i,j) = nP_out; 

        nR_in = nR_out;
        nP_in = nP_out;
    end

end

end