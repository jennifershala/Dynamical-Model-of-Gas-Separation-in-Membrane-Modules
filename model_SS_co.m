function system = model_SS_co(y, N, feed, conditions)


y = y(:); % making sure that y is a column vector.

% the unknowns, or x(1), x(2), x(3) that we want to solve for
xR = y(1:N); % eg. N=5 so xR is from 1 to 5
xP = y(N+1:2*N); % xP is from 6 to 10

% first define boundary conditions. Expected input is a struct.
nR_F = feed.nR;
nP_F = feed.nP;
xR_F = feed.xR;
xP_F = feed.xP;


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
P_ch4 = 5.0897*1e-10; % permeance ch4 [mol&m2.Pa.s]

% calculating the volume and area 

A = (Nf*pi*Do*L)/N;
VR = L*pi*(D^2-Nf*Do^2)/4; % volume retentate side
VP = Nf*L*pi*Di^2/4; % volume permeate side

nR = pR*VR/(R*T*N); % total molar holdup in retentate
nP = pP*VP/(R*T*N); % same for permeate

% variables are xR and xP

fun_xR = zeros(N,1);
fun_xP = zeros(N,1);

for i=1:N
    % setting the boundary condition
    if i == 1
        nR_in = nR_F/nR_F;
        nP_in = nP_F/nR_F;
        xR_in = xR_F;
        xP_in = xP_F;
    end

    J_co2 = P_co2*A*(pR*xR(i) - pP*xP(i))/nR_F;
    J_ch4 = P_ch4*A*(pR*(1-xR(i)) - pP*(1-xP(i)))/nR_F;
    J_tot = J_co2 + J_ch4;

    nR_out = nR_in - J_tot;
    nP_out = nP_in + J_tot;

    fun_xR(i) = (nR_in*xR_in - nR_out*xR(i) - J_co2);
    fun_xP(i) = (nP_in*xP_in - nP_out*xP(i) + J_co2)*nR/nP;

    % update values for next iteration
    nR_in = nR_out;
    nP_in = nP_out;
    xR_in = xR(i);
    xP_in = xP(i);
end

system = [fun_xR; fun_xP];


end