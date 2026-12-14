function [nR,nP] = flowCalculator_counter(xR, xP, feed, permeances, geometry, conditions)

[compartments, time_steps] = size(xR);

nR = zeros(compartments,time_steps);
nP = zeros(compartments,time_steps);

nR_F = feed(1);
nP_F = feed(2);

R = 8.314; % ideal gas constant
T = conditions.T; % Kelvin
pR = conditions.pR; % pressure, retentate [Pa]
pP = conditions.pP; % pressure, permeate [Pa]

L = geometry.L; % fiber length [m]
Nf = geometry.Nf; % number of fibres
D = geometry.D; % inner diameter of membrane module [m]
Di = geometry.Di; % inner diameter of tube [m]
Do = geometry.Do; % outer diameter of tube [m]

P_co2 = permeances(1);
P_ch4 = permeances(2);


% calculating area 
A = (Nf*pi*Do*L)/compartments;

for j=1:time_steps

    % for retentate side
    for i=1:compartments

        J_co2 = P_co2*A*(pR*xR(i,j) - pP*xP(i,j))/nR_F; % made dimensionless
        J_ch4 = P_ch4*A*(pR*(1-xR(i,j)) - pP*(1-xP(i,j)))/nR_F; % ="=
        J_tot = J_co2 + J_ch4;
        
        if i == 1
            nR(i,j) = nR_F/nR_F - J_tot;
            continue
        end

        nR(i,j) = nR(i-1,j) - J_tot;
    end

    % for permeate side
    for k=compartments:-1:1
        J_co2 = P_co2*A*(pR*xR(k,j) - pP*xP(k,j))/nR_F; % made dimensionless
        J_ch4 = P_ch4*A*(pR*(1-xR(k,j)) - pP*(1-xP(k,j)))/nR_F; % ="=
        J_tot = J_co2 + J_ch4;

        if k == compartments
            nP(k,j) = nP_F/nR_F + J_tot;
            continue
        end

        nP(k,j) = nP(k+1,j) + J_tot;
    end

end

end