clc; clear; close all;

%% --- Problem Setup ---
L = 1; H = 1;             % domain size
nx = 100; ny = 100;         % grid points
dx = L/(nx-1); dy = H/(ny-1);

nu = 2.5e-3;              % kinematic viscosity
rho = 1.0;                % density
Re  = 400;                % Reynolds number
u0  = Re*nu/L;            % lid velocity

dt = 0.001;               % time step
max_iter = 5000;          % SIMPLE iterations
tol = 1e-5;               % convergence tolerance
alpha_p = 0.7;            % pressure under-relaxation

%% --- Grid ---
x = linspace(0,L,nx); 
y = linspace(0,H,ny);
[X,Y] = meshgrid(x,y);

%% --- Fields ---
u = zeros(ny,nx); v = zeros(ny,nx); p = zeros(ny,nx);

%% --- SIMPLE Iterations ---
for iter = 1:max_iter
    u_old = u; v_old = v; p_old = p;

    % --- Momentum predictor step ---
    u_star = u; v_star = v;
    for j = 2:ny-1
        for i = 2:nx-1
            % u-momentum
            du2dx  = ((u(j,i)+u(j,i+1))^2 - (u(j,i-1)+u(j,i))^2)/(4*dx);
            duvdy  = ((u(j,i)+u(j+1,i))*(v(j,i)+v(j,i+1)) - ...
                      (u(j,i)+u(j-1,i))*(v(j-1,i)+v(j-1,i+1)))/(4*dy);
            d2udx2 = (u(j,i+1)-2*u(j,i)+u(j,i-1))/dx^2;
            d2udy2 = (u(j+1,i)-2*u(j,i)+u(j-1,i))/dy^2;
            dpdx   = (p(j,i+1)-p(j,i-1))/(2*dx);

            u_star(j,i) = u(j,i) + dt*(-du2dx - duvdy - dpdx/rho + nu*(d2udx2+d2udy2));

            % v-momentum
            dv2dy  = ((v(j,i)+v(j+1,i))^2 - (v(j-1,i)+v(j,i))^2)/(4*dy);
            duvdx  = ((u(j,i)+u(j,i+1))*(v(j,i)+v(j+1,i)) - ...
                      (u(j,i-1)+u(j,i))*(v(j,i-1)+v(j,i)))/(4*dx);
            d2vdx2 = (v(j,i+1)-2*v(j,i)+v(j,i-1))/dx^2;
            d2vdy2 = (v(j+1,i)-2*v(j,i)+v(j-1,i))/dy^2;
            dpdy   = (p(j+1,i)-p(j-1,i))/(2*dy);

            v_star(j,i) = v(j,i) + dt*(-duvdx - dv2dy - dpdy/rho + nu*(d2vdx2+d2vdy2));
        end
    end

    % --- Divergence of u*,v* for continuity ---
    divU = zeros(ny,nx);
    for j = 2:ny-1
        for i = 2:nx-1
            dudx = (u_star(j,i+1)-u_star(j,i-1))/(2*dx);
            dvdy = (v_star(j+1,i)-v_star(j-1,i))/(2*dy);
            divU(j,i) = dudx + dvdy;
        end
    end
    rhs_p = divU / dt;

    % --- Solve Poisson for pressure correction ---
    p_corr = poisson_solver(rhs_p,dx,dy,alpha_p);

    % --- Correct pressure and velocity ---
    p = p + alpha_p*p_corr;
    for j = 2:ny-1
        for i = 2:nx-1
            u(j,i) = u_star(j,i) - dt/rho*(p_corr(j,i+1)-p_corr(j,i-1))/(2*dx);
            v(j,i) = v_star(j,i) - dt/rho*(p_corr(j+1,i)-p_corr(j-1,i))/(2*dy);
        end
    end

    % --- Boundary conditions ---
    u(1,:) = 0; u(end,:) = u0; u(:,1)=0; u(:,end)=0;
    v(1,:)=0; v(end,:)=0; v(:,1)=0; v(:,end)=0;

    % --- Convergence check ---
    res = max(max(abs(u-u_old))) + max(max(abs(v-v_old))) + max(max(abs(p-p_old)));
    if mod(iter,200)==0
        fprintf('Iter %d, Residual = %.3e\n',iter,res);
    end
    if res < tol
        fprintf('Converged at iter = %d\n',iter);
        break;
    end
end

%% --- Derived quantities ---
% Vorticity
omega = zeros(ny,nx);
for j=2:ny-1
    for i=2:nx-1
        omega(j,i) = (v(j,i+1)-v(j,i-1))/(2*dx) - (u(j+1,i)-u(j-1,i))/(2*dy);
    end
end

% Streamfunction from ?²? = -?
psi = poisson_solver(-omega,dx,dy,0.8);

%% --- Plotting (match SV code style) ---
set(groot,'defaultAxesFontSize',14,'defaultTextInterpreter','latex');

% 1. Streamfunction contours
figure;
contourf(X,Y,psi,40,'LineColor','none'); colormap('jet'); colorbar;
axis equal tight;
xlabel('$x$'); ylabel('$y$');
title(sprintf('Streamfunction $\\psi$ (Re=%d)',Re),'FontWeight','bold');

% 2. Vorticity contours
figure;
contourf(X,Y,omega,40,'LineColor','none'); colormap('jet'); colorbar;
axis equal tight;
xlabel('$x$'); ylabel('$y$');
title(sprintf('Vorticity $\\omega$ (Re=%d)',Re),'FontWeight','bold');

% 3. Velocity vector field
figure;
skip = 3;
quiver(X(1:skip:end,1:skip:end),Y(1:skip:end,1:skip:end), ...
       u(1:skip:end,1:skip:end),v(1:skip:end,1:skip:end),'Color',[0 0.3 0.7]);
axis equal tight;
xlabel('$x$'); ylabel('$y$');
title(sprintf('Velocity Field (Re=%d)',Re),'FontWeight','bold');

% 4. Velocity magnitude
figure;
contourf(X,Y,sqrt(u.^2+v.^2),40,'LineColor','none'); colormap('jet'); colorbar;
axis equal tight;
xlabel('$x$'); ylabel('$y$');
title(sprintf('Velocity Magnitude (Re=%d)',Re),'FontWeight','bold');

% 5. Vertical centerline velocity (v vs y at x=0.5)
figure;
plot(v(:,round(nx/2)),y,'b-','LineWidth',2,'Marker','o');
xlabel('$v$'); ylabel('$y$');
title(sprintf('Vertical Velocity at $x=L/2$ (Re=%d)',Re),'FontWeight','bold');
grid on;

% 6. Horizontal centerline velocity (u vs x at y=0.5)
figure;
plot(x,u(round(ny/2),:),'r-','LineWidth',2,'Marker','s');
xlabel('$x$'); ylabel('$u$');
title(sprintf('Horizontal Velocity at $y=H/2$ (Re=%d)',Re),'FontWeight','bold');
grid on;

% 7. Streamlines
figure;
streams = streamslice(X,Y,u,v,2,'cubic');
set(streams,'Color','k','LineWidth',1);
axis equal tight;
xlabel('$x$'); ylabel('$y$');
title(sprintf('Streamlines (Re=%d)',Re),'FontWeight','bold');


%% --- Helper: Poisson Solver (SOR) ---
function phi = poisson_solver(rhs,dx,dy,alpha)
    [ny,nx] = size(rhs);
    phi = zeros(ny,nx);
    tol = 1e-5; maxiter = 5000;
    for it=1:maxiter
        phi_old = phi;
        for j=2:ny-1
            for i=2:nx-1
                phi(j,i) = (1-alpha)*phi(j,i) + ...
                           alpha*(( (phi(j,i+1)+phi(j,i-1))*dy^2 + ...
                                    (phi(j+1,i)+phi(j-1,i))*dx^2 - ...
                                    rhs(j,i)*dx^2*dy^2 ) / (2*(dx^2+dy^2)));
            end
        end
        if max(max(abs(phi-phi_old))) < tol, break; end
    end
end
