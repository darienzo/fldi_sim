%% FLDI Estimation Script
% By: Elizabeth Benitez
% Modified: 23 January 2019
% Reads in a computed eigenfunction and estimates the FLDI signal that
% should be received (includes optical axis sensitivity and vertical beam
% averaging)

read_data = 1;
if read_data
    clear all;
    read_data = 1;
end
clc;
close all;

% inputs
dy = 103e-6;            % distance between beams [m]
dz = 1e-4;              % spatial resolution to take slices at along optical axis [m]
dr = 5e-3;              % resolution to measure in beam radial direcion (normalized by beam waist)
d_theta = pi/150;       % resolution to measure in beam azimuthal direction (out of 2*pi)
L = 0.10;               % distance to measure over [m]

plot_grid = 0;

% constants
R = 8.314;              % gas constant [J/(molK)]
lambda = 632.8e-9;      % wavelength [m]
K = 2.257e-4;           % gladstone-dale constant [m^3/kg]

% derived values
z = -L/2:dz:L/2;
r = 0:dr:2;
theta = 0:d_theta:(2*pi);
[r,theta] = meshgrid(r,theta);

M = length(z);
N = length(r);
T = length(theta);

[x,y] = pol2cart(theta,r);  % location of center of beams
y1 = y - dy;                % y-location of first beam
y2 = y + dy;                % y-location of second beam

% initialized values
d_phi = 0;                  % FLDI beam phase change

% plot grid
if plot_grid
    plot(x,y,'.b');
    grid on;
    axis equal;
end    

% run script
omega = beam_waist(z);      % beam waists
for i = 1:M
    intensity(:,:,i) = fldi_intensity(omega(i),r);
    
    rho_1 = cfd_density(x,y1,z(i));      % density at first beam
    rho_2 = cfd_density(x,y2,z(i));      % density at second beam
    
    n1(:,:,i) = K.*rho_1 + 1;      % index of refraction of first beam
    n2(:,:,i) = K.*rho_2 + 1;      % index of refraction of second beam
end

d_phi_1 = trapz(intensity.*(n1 - n2),3);
d_phi_2 = trapz(d_phi_1,1);
d_phi_3 = trapz(d_phi_2);
d_phi = 2*pi/lambda*d_phi_3;