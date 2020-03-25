%% Rotation Matrix
% By: Elizabeth Benitez
% Modified: 25 March 2020
% 
% Takes in and angle and provides the rotation matrix for that angle
% 
% Inputs:
%   angle = angle to rotate about (degrees)
% 
% Outputs:
%   R = rotation matrix

function R = rotation(angle)
    angle_rad = angle*pi/180;
    R = [cos(angle_rad) -sin(angle_rad); sin(angle_rad) cos(angle_rad)];
end