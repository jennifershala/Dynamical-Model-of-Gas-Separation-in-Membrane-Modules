function [nR,nP] = flowCalculator_counter_multi(xR, xP, feed, geometry, permeances, conditions)

N_comps = numel(permeances);

[n_rows, time_steps] = size(xR);
compartments = n_rows/N_comps;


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

% calculating area 
A = (Nf*pi*Do*L)/compartments;

for k=1:time_steps

    % for retentate side
    J_fluxes = [];
    for l=1:N_comps
        J_fluxes = [J_fluxes; zeros(1,compartments)];
    end
    J_tot = zeros(1,compartments);

    for ii=1:compartments
        for j=1:N_comps
            J_fluxes(j,ii) = permeances(j)*A*(pR*xR((j - 1)*compartments + ii, k) - ...
            pP*xP((j - 1)*compartments + ii, k))/nR_F; 
        end
        J_tot(ii) = sum(J_fluxes(:,ii));
    end

    for i=1:compartments
        if i == 1
            nR(i,k) = nR_F/nR_F - J_tot(i);
            continue
        end
        nR(i,k) = nR(i-1,k) - J_tot(i);
    end


    % for permeate side
    for m=compartments:-1:1

        if m == compartments
            nP(m,k) = nP_F/nR_F + J_tot(m);
            continue
        end

        nP(m,k) = nP(m+1,k) + J_tot(m);
    end

end

end
