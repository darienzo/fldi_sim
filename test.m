%% FLDI Simulation Test
% By: Elizabeth Benitez
% Modified: 26 March 2020
% 
% Uses sinusoidal indes of refraction inputs to measure FLDI transfer function
% (Compare results with Schmidt and Shepherd, 2015)

clear all;
clc;
% close all;
cmap = colormap('lines');

% inputs
dy = 174.5e-6;         % distance between beams [m]
% dy = 0;                % distance between beams [m]
dz = 1e-4;             % spatial resolution to take slices at along optical axis [m]
R = 363;               % number of points in radial direction
T = 300;               % number of points in the angular direction
L = 20e-3;              % max distance to measure over along optical axis [m]
% L = 0;                 % max distance to measure over along optical axis [m]
w0 = 2*3.6338e-06;             % beam waist at focus [m] (if using gaussian approximation, otherwise use 0)
% w0 = 0;
k = logspace(-2,3,300)*1e3;           % wavenumbers of input [1/m]
% k = [100];             % wavenumbers of input [1/m]
n_beams = 2;           % number of beams for FLDI transfer function (1 or 2)

plot_grid = 0;
run_test = 1;
fig_num = 1;

% constants
% lambda = 632.8e-9;      % wavelength [m]
lambda = 532e-9;        % wavelength [m]
K = 2.257e-4;           % gladstone-dale constant [m^3/kg]

% derived values
if n_beams == 1
    dy = 0;
end
% z = [1e-3];
z = -L/2:dz:L/2;
r = logspace(-4,log(2)/log(10),R);
r = [0 r];
R = R + 1;
theta = linspace(0,2*pi,T);

Z = length(z);
k_len = length(k);
[r_mesh,theta_mesh] = meshgrid(r,theta);

[x_mesh,y_mesh] = pol2cart(theta_mesh,r_mesh);  % location of center of beams
x = x_mesh(1,:);
y = y_mesh(:,1);

% initialized values
intensity = zeros(T,R,Z);   % beam intentsity
n1_all = zeros(T,R,length(k));
n2_all = zeros(T,R,length(k));

% plot grid
if plot_grid
    figure(fig_num + 1);
    plot(x_mesh,y_mesh,'.b');
    grid on;
    axis equal;
end    

% run script
if w0 == 0
    omega = beam_waist(z,'zemax');              % beam waists
    w0 = min(omega);
else
    omega = beam_waist(z,'gaussian',lambda,w0);
end
I0 = max(max(fldi_intensity(w0,r_mesh)));
cnt = 0;
total_cnt = length(k)*Z;
h = waitbar(cnt/total_cnt,'Running...');
for k_ind = 1:length(k)
    input = k(k_ind).*cos(k(k_ind).*y);
    for i = 1:Z
        if run_test
            y1 = r_mesh.*sin(theta_mesh).*omega(i)-dy/2;                % y-location of first beam
            y2 = r_mesh.*sin(theta_mesh).*omega(i)+dy/2;                % y-location of second beam

            intensity(:,:,i) = fldi_intensity(omega(i),r_mesh);
            if n_beams == 1
                n1 = k(k_ind).*cos(k(k_ind).*y1);
                n2 = k(k_ind).*cos(k(k_ind).*y2);
            else
                n1 = sin(k(k_ind).*y1)./dy;
                n2 = sin(k(k_ind).*y2)./dy;
            end
            
            n1_all(:,:,k_ind) = n1;
            n2_all(:,:,k_ind) = n2;

            if n_beams == 1
                n_all(:,:,k_ind) = n1_all(:,:,k_ind);
            else
                n_all(:,:,k_ind) = n1_all(:,:,k_ind) - n2_all(:,:,k_ind);
            end
   
            if n_beams == 1
                d_phi_grid = intensity(:,:,i).*(n_all(:,:,k_ind));
            else
                d_phi_grid = intensity(:,:,i).*(n_all(:,:,k_ind));
            end
            
            d_phi_z(i,k_ind) = trapz(r.*omega(i),r.*omega(i).*trapz(theta,d_phi_grid));
%             d_rho(i,k_ind) = lambda/(2*pi*K*L)*d_phi_z(i,k_ind);        % FLDI measured density change
        end
        
        cnt = cnt + 1;
        waitbar(cnt/total_cnt,h,'Running...');
    end
    
    if run_test
        if L == 0
            H(k_ind) = d_phi_z(:,k_ind)./k(k_ind);
        else
            H(k_ind) = trapz(z,d_phi_z(:,k_ind))./(L.*k(k_ind));
        end
    end
    
    H_a0(k_ind) = exp(-w0.^2.*(k(k_ind)).^2/8);
    if L == 0
        H_a1(k_ind) = H_a0(k_ind);
    else
        H_a1(k_ind) = pi.*w0.*sqrt(2*pi)./(k(k_ind).*L/2.*lambda).* ...
            H_a0(k_ind).*erf(k(k_ind).*L/2.*lambda./(2.*sqrt(2).*pi.*w0));
    end
    if n_beams == 2
        H_a(k_ind) = H_a1(k_ind).*2*sin(k(k_ind).*dy./2)./(k(k_ind).*dy);
    else
        H_a(k_ind) = H_a1(k_ind);
    end
end
close(h);

figure(fig_num);
semilogx(k,10*log(H_a)/log(10),'Color',cmap(1,:));
grid on; hold on;
if run_test
    semilogx(k,10*log(H)/log(10),'.','Color',cmap(2,:));
end
ylim([-35 5]);