function system = model_counter(t, y, N, feed, xR_F, xP_F, permeances, geometry, conditions)

y = y(:); % making sure that y is a column vector.

xR = y(1:N); % eg. N=5 so xR is from 1 to 5
xP = y(N+1:2*N); % xP is from 6 to 10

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

P_co2 = permeances(1);
P_ch4 = permeances(2);


% calculating the volume and area 

A = (Nf*pi*Do*L)/N;
VR = L*pi*(D^2-Nf*Do^2)/4; % volume retentate side
VP = Nf*L*pi*Di^2/4; % volume permeate side

nR_tot = pR*VR/(R*T*N); % total molar holdup in retentate 
nP_tot = pP*VP/(R*T*N); % same for permeate

% allocating space for equations to be solved with respect to time.
dxRdt = zeros(N,1);
dxPdt = zeros(N,1);

J_co2 = zeros(1,N);
J_tot = zeros(1,N);
nR = zeros(1,N);
nP = zeros(1,N);

% construct fluxes
for i=1:N
    J_co2(i) = P_co2*A*(pR*xR(i) - pP*xP(i))/nR_F; % made dimensionless
    J_ch4 = P_ch4*A*(pR*(1-xR(i)) - pP*(1-xP(i)))/nR_F; % ="=
    J_tot(i) = J_co2(i) + J_ch4;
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

    if i == 1
        xR_in = xR_F;
        nR_in = nR_F/nR_F;

        nR_out = nR_in - J_tot(i); % dimensionless
        nP_out = nP(i+1) + J_tot(i);

        dxRdt(i) = (nR_in*xR_in - nR_out*xR(i) - J_co2(i)); % this is fine 
        dxPdt(i) = (-nP_out*xP(i) + nP(i+1)*xP(i+1) + J_co2(i))*nR_tot/nP_tot;

        continue

    end

    if i == N
        xP_in = xP_F;
        nP_in = nP_F/nR_F;

        nR_out = nR(i-1) - J_tot(i); % dimensionless
        nP_out = nP_in + J_tot(i);

        dxRdt(i) = (nR(i-1)*xR(i-1) - nR_out*xR(i) - J_co2(i));   
        dxPdt(i) = (-nP_out*xP(i) + nP_in*xP_in + J_co2(i))*nR_tot/nP_tot;  

        break
    end

    nR_out = nR(i-1) - J_tot(i); % dimensionless
    nP_out = nP(i+1) + J_tot(i);

    dxRdt(i) = (nR(i-1)*xR(i-1) - nR_out*xR(i) - J_co2(i)); % this is fine  
    dxPdt(i) = (-nP_out*xP(i) + nP(i+1)*xP(i+1) + J_co2(i))*nR_tot/nP_tot; 

end

system = [dxRdt; dxPdt];

end