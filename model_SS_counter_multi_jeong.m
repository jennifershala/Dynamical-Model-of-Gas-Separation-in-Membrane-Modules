function system = model_SS_counter_multi_jeong(y, N, feed, xR_F, xP_F, permeances, geometry, conditions)

y = y(:); % making sure that y is a column vector.

N_comps = numel(xR_F);

% creates no. unknowns depending on num comps
vars = [];
for i=1:2*N_comps
    if i == 1
        vars = [vars; y(1:N)];
        continue
    end
    vars = [vars; y((i-1)*N+1:i*N)];
end

% from here we construct our ODEs.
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

% calculating the volume and area

% VOLUMES ARE FLIPPED IN CALCULATION FOR JEONG'S RESULT ONLY

A = (Nf*pi*Do*L)/N;
VP = L*pi*(D^2-Nf*Do^2)/4; % volume retentate side
VR = Nf*L*pi*Di^2/4; % volume permeate side

nR_tot = pR*VR/(R*T*N); % total molar holdup in retentate
nP_tot = pP*VP/(R*T*N); % same for permeate

% allocating space for equations to be solved with respect to time.
eqs = [];
for j = 1:2
    for i=1:N_comps
        eqs = [eqs; zeros(N,1)];
    end
    
end
% should give xAR, xBR, xCR, xAP, xBP, xCP as system

% add in fluxes
J_fluxes = [];
for i=1:N_comps
    J_fluxes = [J_fluxes; zeros(1,N)];
end

J_tot = zeros(1,N);
nR = zeros(1,N);
nP = zeros(1,N);


% construct fluxes
for i=1:N
    for j=1:N_comps
        J_fluxes(j,i) = permeances(j)*A*(pR*vars((j - 1)*N + i) - ...
            pP*vars((N_comps + j - 1)*N + i))/nR_F; 
    end
    J_tot(i) = sum(J_fluxes(:,i));
end

% construct flows, nR
for i=1:N
    if i == 1
        nR(i) = nR_F/nR_F - J_tot(i);
        continue
    end
    nR(i) = nR(i-1) - J_tot(i);
end

if min(nR) < 0
    error('Negative retentate flow')
end


% construct flows, nP
for i=N:-1:1
    if i == N
        nP(i) = nP_F/nR_F + J_tot(i);
        continue
    end
    nP(i) = nP(i+1) + J_tot(i);
end


% construct equations
for i=1:N
    for j=1:N_comps
        if i == 1
            xR_in = xR_F(j);
            nR_in = nR_F/nR_F;
    
            nR_out = nR_in - J_tot(i); % dimensionless
            nP_out = nP(i+1) + J_tot(i);

            eqs((j-1)*N + i) = (nR_in*xR_in - nR_out*vars((j - 1)*N + i) - J_fluxes(j,i));

            eqs((N_comps+j-1)*N + i) = (-nP_out*vars((N_comps + j - 1)*N + i) + ...
                nP(i+1)*vars((N_comps + j - 1)*N + i +1) + J_fluxes(j,i))*nR_tot/nP_tot;
    
            continue
    
        end
    
        if i == N
            xP_in = xP_F(j);
            nP_in = nP_F/nR_F;
    
            nR_out = nR(i-1) - J_tot(i); % dimensionless
            nP_out = nP_in + J_tot(i);

            eqs((j-1)*N + i) = (nR(i-1)*vars((j - 1)*N + i -1) - ...
                nR_out*vars((j - 1)*N + i) - J_fluxes(j,i));

            eqs((N_comps+j-1)*N + i) = (-nP_out*vars((N_comps + j - 1)*N + i) + ...
                nP_in*xP_in + J_fluxes(j,i))*nR_tot/nP_tot;
    
            continue
        end
    
        nR_out = nR(i-1) - J_tot(i); % dimensionless
        nP_out = nP(i+1) + J_tot(i);

        %
        eqs((j-1)*N + i) = (nR(i-1)*vars((j - 1)*N + i -1) - ...
            nR_out*vars((j - 1)*N + i) - J_fluxes(j,i));

        eqs((N_comps+j-1)*N + i) = (-nP_out*vars((N_comps + j - 1)*N + i) + ...
            nP(i+1)*vars((N_comps + j - 1)*N + i +1) + J_fluxes(j,i))*nR_tot/nP_tot;
        %
    end
end

system = eqs;

end
