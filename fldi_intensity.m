%% FLDI Intensity
% By: Elizabeth Benitez
% Modified: 25 March 2020
% 
% Takes in relative spatial location and gives back relative FLDI beam
% intensity at that location (assumes gaussian beam)
% 
% Inputs:
%   z = optical axis location (0 at focal point) [m]
%   r = distance from center of beam [0-1, where 0 is at beam center and 1 is at beam edge]
% 
% Outputs:
%   intensity = relative FLDI beam intensity [0-1, where 1 is peak intensity at center of focii]

function intensity = fldi_intensity(omega, r)
    r = r.*omega;
    intensity = 2./(omega.^2.*pi).*exp(-2.*r.^2./(omega.^2));    
end