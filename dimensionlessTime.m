function time_star = dimensionlessTime(time, feed, N, conditions)

R = 8.314; % ideal gas constant
T = conditions.T; % Kelvin
L = 0.5; % fiber length [m]
Nf = 20000; % number of fibres
D = 0.1; % inner diameter of membrane module [m]
Di = 200*1e-6; % inner diameter of tube [m]
Do = 400*1e-6; % outer diameter of tube [m]
pR = conditions.pR; % pressure, retentate [Pa]

VR = L*pi*(D^2-Nf*Do^2)/4; % volume retentate side

nR_F = feed.nR;

nR = pR*VR/(R*T*N); 

time_star = time./(nR/nR_F);


end