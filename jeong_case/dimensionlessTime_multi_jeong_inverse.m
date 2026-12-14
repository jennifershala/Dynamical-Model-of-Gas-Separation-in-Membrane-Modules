function time = dimensionlessTime_multi_jeong_inverse(time_star, feed, N, geometry, conditions)

R = 8.314; % ideal gas constant
T = conditions.T; % Kelvin
pR = conditions.pR; % pressure, retentate [Pa]
pP = conditions.pP; % pressure, permeate [Pa]

L = geometry.L; % fiber length [m]
Nf = geometry.Nf; % number of fibres
D = geometry.D; % inner diameter of membrane module [m]
Di = geometry.Di; % inner diameter of tube [m]
Do = geometry.Do; % outer diameter of tube [m]

VP = Nf*L*pi*Di^2/4; % volume retentate side

nR_F = feed(1);

nR = pR*VP/(R*T*N); 

time = time_star.*(nR/nR_F);


end