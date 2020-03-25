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
% close all;

% pathname = 'D:\Liz\Dropbox\grad_school\phd\lab\fldi\eigenfunctions\nonseparating\EIGEN_x0_362m\';
% pathname = 'C:\Users\Liz\Dropbox\grad_school\phd\lab\fldi\eigenfunctions\7deg_cone\';
% pathname = 'M:\grad_school\phd\lab\fldi\eigenfunctions\EIGEN_x0_651m';
% pathname = ['B:\Documents\grad_school\phd\lab\stabl_data\M=6\7deg_straight_isothermal\' ...
%     'PSE_results_140_eig250\'];
pathname = ['E:\stabl_data\M=6\SEB2LIZ_17nov2019\CCF_5_0_10\M6_10_76bar_430K_Rem11_6K\' ...
    'EIG_VEC_ON_CONE\EIG_VEC_s0_300m_f220kHz_beta_0\'];
filename = [pathname filesep 'eigf.dat'];

% options
MODEL = 2;                  % 0 = 7deg cone
                            % 1 = 3.5deg cone-cylinder-flare
                            % 2 = 10deg cone-cylinder-flare
PLOT = 0;                   % 0 = do not plot
                            % 1 = plot final results only
                            % 2 = plot everything
RUN = 1;
DIAGRAM = 0;                % generate eigenfunction diagram
AVE_BP = 1;                 % spatially average signal across beam profile

% ZONE = 38;                  % zone of interest (0.387 m)
% ZONE = 106;                 % zone of interest (0.577 m)
% ZONE = 117;                 % zone of interest (0.606 m)
% ZONE = 88;                  % zone of interest (corner)
ZONE = 40;                  % zone of interest (0.397 m)
XVAR = 'n/nedge';                 % x-variable name
% YVAR = {'rhofa','n/nedge'}; % y-variable name(s)
% YVAR = {'rhofa'}; % y-variable name(s)
% XVAR = 'n/nedge';           % x-variable name
YVAR = {'arho'};            % y-variable name(s)

loc = 0.606;               % beam location axially along model (m)
h0 = 0.1e-3:0.05e-3:4e-3;      % height of beam normal to model (m)
% h0 = 1.0e-3;
% h0 = 0.2e-3:0.4e-3:1.8e-3;
L = 0.065;                   % length to average over (m)
factor = 1;               % factor to scale eigenfunctions by in diagram
iter = 1e-4;                % step to integrate over (m)
dphi_data = zeros(length(h0),2);

lambda = 632.8e-9;          % wavelength (m)
K = 2.2244e-4*(1 + (6.7132e-8/lambda)^2);   % gladstone-dale constant

% get density data
if read_data
    [y,data] = parse_tecplot(filename,ZONE,XVAR,YVAR);
end
rho0 = data(:,1);
max(rho0)
% bl = y(end)/data(end,2)    % boundary layer thickness (m)
bl = 1.76e-3;              % bl at 0.387 m
% bl = 1.78e-3;               % bl at 0.577 m
% bl = 1.27e-3;             % bl at 0.606 m
% bl = 6.57e-3;             % bl at corner
y = y.*bl;
% y = y/1000;

% get sensitivity data
load('sens_window_lorentz.mat');
sx = sx./1000;
sy = sy./max(sy);

if PLOT == 2
    figure(1);
    plot(rho0,y*1000,'linewidth',2);
    grid on;    hold on;
%     xlabel('$\rho''(y)$','Interpreter','latex');
%     ylabel(['$y$' ' (mm)'],'interpreter','latex');
    xlabel(['$\rho''(z)$' ' (kg/m$^3$)'],'Interpreter','latex');
    ylabel(['$h$' ' (mm)'],'interpreter','latex');
    hold on;
    
    figure(2);
    plot(sx*1000,sy,'linewidth',2);
    grid on;    hold on;
    xlabel(['$z$' ' (mm)'],'interpreter','latex');
    ylabel('$g(z)$','Interpreter','latex');
end

% get radius of rotation
%   r0    = radius at start of conical section
%   x0    = axial location at start of conical section
%   x     = axial location of beams relative to start of conical section
%   theta = angle of conical section
if MODEL == 0
    r0 = 0;
    x0 = 0;
    x = loc - x0;
    theta = 7.0*pi/180;
else
    r0 = convlength(1.375,'in','m');
    x0_in = 4.286 + 11.430 + 1.5 + 3.5;
    x0 = convlength(x0_in,'in','m');
    x = loc - x0;
    if MODEL == 1
        theta = 3.5*pi/180;
    else
        theta = 10*pi/180;
    end
end
r = r0 + x*tan(theta);

if DIAGRAM
    x_diagram = -r:1e-4:r+1e-4;
    y_diagram = sqrt(r^2 - x_diagram.^2);
    bl_diagram = sqrt((r+bl)^2 - x_diagram.^2);
    
    figure(999);
    pl1 = plot(x_diagram,y_diagram,'k','linewidth',2);
    grid on; hold on;
    pl2 = plot(x_diagram,bl_diagram,'k--','linewidth',2);
    
    angles = [-50:10:50];
    eig_data0 = [rho0'*factor;y'];
    for i = 1:length(angles)
        rot = R(angles(i));
        eig_data(i:i+1,:) = rot*eig_data0;
        pl3 = plot(eig_data(i,:)-r*sind(angles(i)),eig_data(i+1,:)+r*cosd(angles(i)), ...
            'b','linewidth',1.2);
    end
    
    shift = r + h0(1);
    % using fitted data from vertical beam measurements (parabola from -5.5
    % mm to 5.5 mm, otherwise linear)
    i1 = find(abs(x_diagram + 0.0055) < 5e-5);
    i2 = find(abs(x_diagram - 0.0055) < 5e-5);
    line1a = -7.0964e-2.*x_diagram - 1.0265e-4;
    line1b = 5.6514.*x_diagram.^2 + 3.9126e-3.*x_diagram + 1.2542e-4;
    line1c = -7.0964e-2.*(-x_diagram) - 1.0265e-4;
    line1 = [line1a(1:i1) line1b(i1+1:i2) line1c(i2+1:end)]./2 + shift;
    line2a = 7.0964e-2.*x_diagram + 1.0265e-4;
    line2b = -5.6514.*x_diagram.^2 - 3.9126e-3.*x_diagram - 1.2542e-4;
    line2c = 7.0964e-2.*(-x_diagram) + 1.0265e-4;
    line2 = [line2a(1:i1) line2b(i1+1:i2) line2c(i2+1:end)]./2 + shift;
    plot(x_diagram,line1,'r')
    plot(x_diagram,line2,'r')
    xfill = [x_diagram, fliplr(x_diagram)];
    inBetween = [line1, fliplr(line2)];
    pl4 = fill(xfill, inBetween, 'r');
    
    ylim([r-r/2 r+r/2]);
    xlim([-L/2 L/2]);
    axis equal
    xlabel(['$z$' ' (m)'],'interpreter','latex');
    ylabel(['$x+r$' ' (m)'],'interpreter','latex');
    legend([pl1 pl2 pl3 pl4],{'model surface','boundary layer','density eigenfunctions', ...
        'laser beam'})
end

if RUN
% find averaged density fluctuation values across area of interest for each
% height above model
for i = 1:length(h0)
    z = -L/2:iter:L/2;
    z_mm = z*1000;
    N = length(z);
    h = zeros(1,N);
    rho_meas = zeros(1,N);
    for j = 1:N
        h(j) = sqrt(z(j)^2+(h0(i)+r)^2) - r;
        if abs(z(j)) <= 5.5e-3;
            dh(j) = 5.6514.*z(j).^2 + 3.9126e-3.*z(j) + 1.2542e-4;
        elseif z(j) < -5.5e-3
            dh(j) = -7.0964e-2.*z(j) - 1.0265e-4;
        else
            dh(j) = 7.0964e-2.*z(j) - 1.0265e-4;
        end
        if AVE_BP
            heights = [h(j)-dh(j)/2:1e-6:h(j)+dh(j)/2];
        else
            heights = h(j);
        end
        all_rho = interp1(y,rho0,heights,'linear','extrap');
        rho(j) = mean(all_rho);
        g(j) = interp1(sx,sy,z(j),'linear','extrap');
    end

    d_phi = 2*pi/lambda*K*trapz(z,rho.*g);
%     disp(['h = ' num2str(h0(i)*1000) ' mm, d_phi = ' num2str(d_phi)]);
    dphi_data(i,1) = h0(i)*1000;
    dphi_data(i,2) = d_phi;
    if PLOT
        figure(3);
        plot(z_mm,rho,'linewidth',2,'displayname',['h = ' num2str(h0(i)*1000) 'mm']);
        grid on;    hold on;
        xlabel(['$z$' ' (mm)'],'interpreter','latex');
        ylabel(['$\bar{\rho''}(z)$' ' (kg/m$^3$)'],'Interpreter','latex');
        legend(gca,'show');

        figure(4);
        plot(z_mm,rho.*g,'linewidth',2,'displayname',['h = ' num2str(h0(i)*1000) 'mm']);
        grid on;    hold on;
        xlabel(['$z$' ' (mm)'],'interpreter','latex');
        ylabel(['$\bar{\rho''}(z)\times g(z)$' ' (kg/m$^2$)'],'Interpreter','latex');
        legend(gca,'show');
    end
end
end

function rot_matrix = R(angle)
    angle_rad = angle*pi/180;
    rot_matrix = [cos(angle_rad) -sin(angle_rad); sin(angle_rad) cos(angle_rad)];
end