% ================================================================
%  Lid-Driven Cavity Flow Solver (Streamfunction–Vorticity Formulation)
% ================================================================
% Author   : Girish Varma C
% Institute: Indian Institute of Technology Kanpur
% Description:
%   This MATLAB code solves the 2D lid-driven cavity problem
%   using the Streamfunction–Vorticity (?–?) formulation.
%   The solver employs:
%       - Finite Difference Method (FDM)
%       - Explicit central differencing for advection
%       - Successive Over-Relaxation (SOR) for the Poisson equation
%       - Adaptive time-stepping based on CFL and diffusion limits
%       - Second-order vorticity boundary conditions
%
% Output:
%   - Streamfunction contours
%   - Vorticity contours
%   - Velocity vector field
%   - Velocity magnitude contours
%   - Centerline velocity profiles (u and v)
%   - Streamlines
%
% Note:
%   Reynolds number (Re) is user-defined and sets lid velocity u0.
% 
%
% ================================================================
clc; clear; close all;

%% --- Problem Definition ---
L  = 1;                % Length of cavity (m)
H  = 1;                % Height of cavity (m)
nu = 2.5e-3;           % Kinematic viscosity (m^2/s)
Re = 400;              % <<< Reynolds number >>> 
u0 = Re * nu / L;      % Lid velocity from Re
fprintf('Re = %.1f, u0 = %.3f m/s\n', Re, u0);

%% --- Grid ---
nx = 100; dx = L/(nx-1);
ny = round(H/dx)+1; dy = H/(ny-1);
x  = linspace(0,L,nx);
y  = linspace(0,H,ny);
[X,Y] = meshgrid(x,y);
dx2 = dx^2; dy2 = dy^2; denom = 2/dx2 + 2/dy2;

%% --- Fields ---
psi   = zeros(ny,nx);
omega = zeros(ny,nx);
u     = zeros(ny,nx);
v     = zeros(ny,nx);

%% --- Parameters ---
max_outer = 200000;
SOR_psi   = 1.8;
tol_psi   = 1e-3;    % Poisson residual tolerance
tol_w     = 1e-3;    % omega convergence tolerance
alpha_w   = 0.7;     % under-relaxation for omega
max_sor   = 800;

%% --- Initialize vorticity BC ---
omega = apply_wbc(omega, psi, u0, dx, dy);

%% --- Time Marching ---
for iter = 1:max_outer
    omega_old = omega;

    %% (1) Solve Poisson ?²? = -? with SOR until residual < tol_psi
    for k = 1:max_sor
        res = 0;
        for j = 2:ny-1
            for i = 2:nx-1
                rhs = (psi(j,i+1)+psi(j,i-1))/dx2 + ...
                      (psi(j+1,i)+psi(j-1,i))/dy2 + omega(j,i);
                newpsi = (1-SOR_psi)*psi(j,i) + (SOR_psi/denom)*rhs;
                res = max(res, abs(newpsi - psi(j,i)));
                psi(j,i) = newpsi;
            end
        end
        if res < tol_psi, break; end
    end

    %% (2) Velocities from streamfunction
    u(2:ny-1,2:nx-1) = (psi(3:ny,2:nx-1) - psi(1:ny-2,2:nx-1))/(2*dy);
    v(2:ny-1,2:nx-1) = -(psi(2:ny-1,3:nx) - psi(2:ny-1,1:nx-2))/(2*dx);

    %% (3) Adaptive dt
    umax = max(abs(u(:))); if umax==0, umax=1e-12; end
    vmax = max(abs(v(:))); if vmax==0, vmax=1e-12; end
    dt_adv  = 0.5 * min(dx/umax, dy/vmax);
    dt_diff = 0.25 * dx2 / nu;
    dt = min([1e-3, dt_adv, dt_diff]);

    %% (4) Update vorticity (explicit central scheme)
    for j = 2:ny-1
        for i = 2:nx-1
            dwdx  = (omega(j,i+1)-omega(j,i-1))/(2*dx);
            dwdy  = (omega(j+1,i)-omega(j-1,i))/(2*dy);
            d2wdx2 = (omega(j,i+1)-2*omega(j,i)+omega(j,i-1))/dx2;
            d2wdy2 = (omega(j+1,i)-2*omega(j,i)+omega(j-1,i))/dy2;

            adv = -u(j,i)*dwdx - v(j,i)*dwdy;
            diff = nu*(d2wdx2 + d2wdy2);

            omega(j,i) = omega(j,i) + alpha_w*dt*(adv + diff);
        end
    end

    %% (5) Reapply vorticity BCs
    omega = apply_wbc(omega, psi, u0, dx, dy);

    %% (6) Convergence check
    err = max(abs(omega(:)-omega_old(:)));
    if mod(iter,200)==0
        fprintf('Iter %d, dt=%.2e, err=%.2e\n', iter, dt, err);
    end
    if err < tol_w
        fprintf('Converged at iteration %d\n', iter);
        break;
    end
end

%% --- Final velocities ---
u(2:ny-1,2:nx-1) = (psi(3:ny,2:nx-1)-psi(1:ny-2,2:nx-1))/(2*dy);
v(2:ny-1,2:nx-1) = -(psi(2:ny-1,3:nx)-psi(2:ny-1,1:nx-2))/(2*dx);

%% =========================
%% === PLOTTING SECTION ===
%% =========================
set(groot,'defaultAxesFontSize',14,'defaultTextInterpreter','latex');

% 1. Streamfunction contours
figure;
contourf(X,Y,psi,40,'LineColor','none'); colormap('jet'); colorbar;
axis equal tight;
xlabel('$x$ [m]'); ylabel('$y$ [m]');
title(sprintf('Streamfunction $\\psi$ (Re = %d)',Re),'FontWeight','bold');
grid on; box on;

% 2. Vorticity contours
figure;
contourf(X,Y,omega,40,'LineColor','none'); colormap('jet'); colorbar;
axis equal tight;
xlabel('$x$ [m]'); ylabel('$y$ [m]');
title(sprintf('Vorticity $\\omega$ (Re = %d)',Re),'FontWeight','bold');
grid on; box on;

% 3. Velocity vector field
figure;
skip = 3; % subsampling for clarity
quiver(X(1:skip:end,1:skip:end),Y(1:skip:end,1:skip:end), ...
       u(1:skip:end,1:skip:end),v(1:skip:end,1:skip:end), ...
       'Color',[0 0.3 0.7],'LineWidth',1);
axis equal tight;
xlabel('$x$ [m]'); ylabel('$y$ [m]');
title(sprintf('Velocity Vector Field (Re = %d)',Re),'FontWeight','bold');
grid on; box on;

% 4. Velocity magnitude
figure;
contourf(X,Y,sqrt(u.^2+v.^2),40,'LineColor','none'); colormap('jet'); colorbar;
axis equal tight;
xlabel('$x$ [m]'); ylabel('$y$ [m]');
title(sprintf('Velocity Magnitude $|\\mathbf{u}|$ (Re = %d)',Re),'FontWeight','bold');
grid on; box on;

% 5. Centerline v-velocity profile (vertical)
figure;
plot(v(:,round(nx/2)),y,'b-','LineWidth',2,'Marker','o','MarkerIndices',1:8:ny);
xlabel('$v$ [m/s]'); ylabel('$y$ [m]');
title(sprintf('Vertical Velocity at $x=L/2$ (Re = %d)',Re),'FontWeight','bold');
grid on; box on;

% 6. Centerline u-velocity profile (horizontal)
figure;
plot(x,u(round(ny/2),:),'r-','LineWidth',2,'Marker','s','MarkerIndices',1:8:nx);
xlabel('$x$ [m]'); ylabel('$u$ [m/s]');
title(sprintf('Horizontal Velocity at $y=H/2$ (Re = %d)',Re),'FontWeight','bold');
grid on; box on;

% 7. Streamlines
figure;
streams = streamslice(X,Y,u,v,2,'cubic');
set(streams,'Color','k','LineWidth',1);
axis equal tight;
xlabel('$x$ [m]'); ylabel('$y$ [m]');
title(sprintf('Streamlines (Re = %d)',Re),'FontWeight','bold');
grid on; box on;

%% =========================
%% === Helper Function ===
%% =========================
function omega = apply_wbc(omega, psi, u0, dx, dy)
    dx2 = dx^2; dy2 = dy^2;
    ny = size(omega,1); nx = size(omega,2);

    % Walls
    omega(1,:)  = -(2*psi(2,:)) / dy2;                         % bottom
    omega(ny,:) = -(2*psi(ny-1,:) + 2*u0*dy) / dy2;            % top (lid)
    omega(:,1)  = -(2*psi(:,2)) / dx2;                         % left
    omega(:,nx) = -(2*psi(:,nx-1)) / dx2;                      % right

    % Corners (average of adjacent sides)
    omega(1,1)     = 0.5*(omega(1,2)   + omega(2,1));
    omega(1,nx)    = 0.5*(omega(1,nx-1)+ omega(2,nx));
    omega(ny,1)    = 0.5*(omega(ny,2)  + omega(ny-1,1));
    omega(ny,nx)   = 0.5*(omega(ny,nx-1)+omega(ny-1,nx));
end