%% FLDI Beam Waist
% By: Elizabeth Benitez
% Modified: 25 March 2020
% 
% Takes in relative spatial location on optical axis and gives back beam
% waist in meters
% 
% Inputs:
%   z = optical axis location (0 at focal point) [m]
% 
% Outputs:
%   omega = beam waist (m)

function omega = fldi_intensity(z,lambda)
    % beam waists as a function of z (from measured and computed data)
    if nargin < 2
        i1 = find(abs(z) <= 5.5e-3);
        i2 = find(z < -5.5e-3);
        i3 = find(z > 5.5e-3);
        
        omega(i1) = 5.6514.*z(i1).^2 + 3.9126e-3.*z(i1) + 1.2542e-4;
        omega(i2) = -7.0964e-2.*z(i2) - 1.0265e-4;
        omega(i3) = 7.0964e-2.*z(i3) - 1.0265e-4;
        omega = abs(omega);
    else
        omega_0 = 0.15e-3;
        omega = sqrt(omega_0.^2.*(1 + (lambda.*z./(pi.*omega_0.^2)).^2));
    end
end