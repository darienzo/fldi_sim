%% CFD Density
% By: Elizabeth Benitez
% Modified: 25 March 2020
% 
% Takes in relative spatial location and gives flow states at that location
% 
% Inputs:
%   z   = optical axis location (0 at focal point)

function density = cfd_density(x,y,z)
    n = size(x);
    density = ones(n(1),n(2),length(z)).*y;
end