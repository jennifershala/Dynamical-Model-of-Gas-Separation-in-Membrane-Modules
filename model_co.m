function system = model_co(t, y, N, feed, conditions)

% N is the number of compartments chosen for the model

% feed, or boundary, is the feed conditions for the model.
% This is only for the first compartment. The other compartments
% receive its boundary conditions from the last compartment

% system is the entire system of ODEs that needs to be solved by
% the ODE solver. The ODE solver only solves for time steps, whilst the 
% compartments solve for the spatial problem. That's also why we expect
% more compartment to result in a finer solution (space wise).

% Essentially the overall system that we're building will have dimension
% nNx1 in which n is the number of ODEs in the system for only one
% compartment, and N is the number of compartments that we have.

% The system might be implicit. The equations can
% be simplified to simple system of:

                    % f = @(t,x)[a - b*x(1) - c;
                    %           d*x(1) - e*x(2) - f;
                    %           etc...]

% each line here is for one compartment, the RK solver solves the time
% steps all at the same time, with the understanding that the compartments
% depend on each other's solutions. 

% Now, this will require initial conditions for each compartment. These
% needs to be solved from steady state. We'll come back to that later.

% As to why the model takes in t and y, is because when feeding the ODE
% solver the equations later, this function becomes the actual function we
% feed it. We're constructing our system of ODEs here.

% We need to decide our setup for the system. We can choose to do column
% vectors, because this is more intuitive when explaining how this works
% when solving stepwise.

y = y(:); % making sure that y is a column vector.

% the unknowns, or x(1), x(2), x(3) that we want to solve for
xR = y(1:N); % eg. N=5 so xR is from 1 to 5
xP = y(N+1:2*N); % xP is from 6 to 10

% from here we construct our ODEs.
% first define boundary conditions. Expected input is a struct.
nR_F = feed.nR;
nP_F = feed.nP;
xR_F = feed.xR;
xP_F = feed.xP;

% we also define other important variables
% data is derived from 
% https://www.sciencedirect.com/science/article/abs/pii/S0376738826001584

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

% P_co2 = 0.3112*1e-7;
% P_ch4 = 0.0124*1e-7;

% calculating the volume and area 

A = (Nf*pi*Do*L)/N;
VR = L*pi*(D^2-Nf*Do^2)/4; % volume retentate side
VP = Nf*L*pi*Di^2/4; % volume permeate side

nR = pR*VR/(R*T*N); % total molar holdup in retentate % mol
nP = pP*VP/(R*T*N); % same for permeate

% allocating space for equations to be solved with respect to time.
dxRdt = zeros(N,1);
dxPdt = zeros(N,1);


for i=1:N
    % setting the boundary condition
    if i == 1
        nR_in = nR_F/nR_F; % made dimensionless
        nP_in = nP_F/nR_F;
        xR_in = xR_F;
        xP_in = xP_F;
    end

    J_co2 = P_co2*A*(pR*xR(i) - pP*xP(i))/nR_F; % made dimensionless
    J_ch4 = P_ch4*A*(pR*(1-xR(i)) - pP*(1-xP(i)))/nR_F; % ="=
    J_tot = J_co2 + J_ch4;

    nR_out = nR_in - J_tot; % dimensionless
    nP_out = nP_in + J_tot;

    % These are wrong
    % dxRdt(i) = (nR_in*xR_in - nR_out*xR(i) - J_co2)*nR_F/nR;  
    % dxPdt(i) = (nP_in*xP_in - nP_out*xP(i) + J_co2)*nR_F/nP; 

    % These are right
    dxRdt(i) = (nR_in*xR_in - nR_out*xR(i) - J_co2);  
    dxPdt(i) = (nP_in*xP_in - nP_out*xP(i) + J_co2)*nR/nP; 

    % update values for next iteration
    nR_in = nR_out;
    nP_in = nP_out;
    xR_in = xR(i);
    xP_in = xP(i);

end

system = [dxRdt; dxPdt];


end