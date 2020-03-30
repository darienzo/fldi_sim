%% FLDI Simulation Script
% By: Elizabeth Benitez
% Modified: 26 March 2020
% 
% Reads in densities from CFD and estimates the FLDI signal that should be
% measured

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
% w0 = 25e-6;             % beam waist at focus (if using gaussian approximation, otherwise use 0)
w0 = 7e-6;

plot_grid = 0;

% constants
R = 8.314;              % gas constant [J/(molK)]
lambda = 632.8e-9;      % wavelength [m]
K = 2.257e-4;           % gladstone-dale constant [m^3/kg]

% derived values
z = -L/2:dz:L/2;
r = 0:dr:2;
theta = 0:d_theta:(2*pi);

Z = length(z);
R = length(r);
T = length(theta);
[r_mesh,theta_mesh] = meshgrid(r,theta);

[x,y] = pol2cart(theta_mesh,r_mesh);  % location of center of beams
y1 = y - dy;                % y-location of first beam
y2 = y + dy;                % y-location of second beam

% initialized values
intensity = zeros(T,R,Z);   % beam intentsity
n1 = zeros(T,R,Z);          % index of refraction of first beam
n2 = zeros(T,R,Z);          % index of refraction of second beam
d_phi_grid = zeros(T,R);

% plot grid
if plot_grid
    plot(x,y,'.b');
    grid on;
    axis equal;
end    

% run script
if w0 == 0
    omega = beam_waist(z,'zemax');              % beam waists
else
    omega = beam_waist(z,'gaussian',lambda,w0);
end
I0 = max(max(fldi_intensity(w0,r_mesh)));
for i = 1:Z
    intensity(:,:,i) = fldi_intensity(omega(i),r_mesh);
    
    rho_1 = cfd_density(x,y1,z(i));     % density at first beam
    rho_2 = cfd_density(x,y2,z(i));     % density at second beam
    d_rho_data = rho_1 - rho_2;
    
    n1(:,:,i) = K.*rho_1 + 1;
    n2(:,:,i) = K.*rho_2 + 1;
    
    d_phi_grid = d_phi_grid + intensity./I0.*(n1 - n2).*dz;
end

d_phi = 2*pi/lambda*trapz(r,r.*trapz(theta,d_phi_grid));   % beam phase change
d_rho = lambda/(2*pi*K*L)*d_phi;        % FLDI measured density change