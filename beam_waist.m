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

function omega = fldi_intensity(z,type,lambda,omega_0)
    % beam waists as a function of z (from measured and computed data)
    if nargin < 2
        i1 = find(abs(z) <= 5.5e-3);
        i2 = find(abs(z) > 5.5e-3);
        
        omega(i1) = 5.6514.*z(i1).^2 + 3.9126e-3.*z(i1) + 1.2542e-4;
        omega(i2) = 7.0964e-2.*abs(z(i2)) - 1.0265e-4;
        omega = abs(omega);
    elseif strcmpi(type,'zemax')
        i1 = find(abs(z) <= 5e-3);
        i2 = find(z < -5e-3);
        i3 = find(z > 5e-3);
        
        omega(i1) = 5.344726075140501.*(z(i1)*1e3).^2 + 3.706136362056426.*(z(i1)*1e3) + 47.220921155071863;
        omega(i2) = -34.321509114466537.*(z(i2)*1e3) - 17.654456059700088;
        omega(i3) = 34.367200832212099.*(z(i3)*1e3) + 17.049105160212541;
        omega = omega*1e-6;
    elseif strcmpi(type,'gaussian')
        omega = sqrt(omega_0.^2.*(1 + (lambda.*z./(pi.*omega_0.^2)).^2));
    end
end