function time_star = dimensionlessTime_counter(time, feed, N, geometry, conditions)

R = 8.314; % ideal gas constant
T = conditions.T; % Kelvin
pR = conditions.pR; % pressure, retentate [Pa]
pP = conditions.pP; % pressure, permeate [Pa]

L = geometry.L; % fiber length [m]
Nf = geometry.Nf; % number of fibres
D = geometry.D; % inner diameter of membrane module [m]
Di = geometry.Di; % inner diameter of tube [m]
Do = geometry.Do; % outer diameter of tube [m]

VR = L*pi*(D^2-Nf*Do^2)/4; % volume retentate side

nR_F = feed(1);

nR = pR*VR/(R*T*N); 

time_star = time./(nR/nR_F);


end