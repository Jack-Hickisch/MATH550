clc, clear, close all

[xdomain,ydomain] = deal([0,2*pi]);
tdomain = [0,2*pi];
N =  [64,128];
Err_goals = [5e-2;1e-3;5e-6];
h =  (xdomain(2)-xdomain(1))./(N-1); % step sizes (same for x and y in this case)

% methods = 1:1:6;
methods = 1:1:6;
method_names = {'Forward Euler','Backward Euler','Crank-Nicolson','Explicit Midpoint (RK2)','BDF2','RK4'};

divisions_0 = [5712;629;419;2514;419;1848]; %played with these to get them to work

[x,y,X,Y,AN_u_t_end] = deal(cell(length(N),1));  % setup stuff for each N

[calc.dt, calc.error, calc.u] = deal(cell(length(methods),100));

for n = 1:length(N)
    x{n} = linspace(xdomain(1),xdomain(2),N(n));
    y{n} = linspace(ydomain(1),ydomain(2),N(n));
    [X{n},Y{n}] = meshgrid(x{n},y{n});
    AN_u_t_end{n} = cos(10*tdomain(2))*sin(X{n}).*sin(Y{n});
end

timelimit = 8;
p1 = tiledlayout(2, 3, 'TileSpacing', 'compact');

for m = 1:length(methods)
    for n = 1:length(N)
        dt_maxs_found = 0;
        divisions = divisions_0(m);
        i = 1;
        tic;
        while toc < timelimit*m %dt_maxs_found < length(Err_goals) && divisions < 25000
            calc.dt{m,i,n} = (tdomain(2)-tdomain(1))/divisions;
            calc.u{m,i,n} = FD_Method_Result(methods(m),calc.dt{m,i},tdomain,h(n),X{n},Y{n});
            calc.error{m,i,n} = Error_Calc(calc.u{m,i,n},AN_u_t_end{n});
            if dt_maxs_found == length(Err_goals)
                %do nothing
            elseif calc.error{m,i,n} <= Err_goals(dt_maxs_found + 1)
                dt_maxs_found = dt_maxs_found + 1;
            end
            divisions = 2*divisions;
            i = i + 1;
        end
    end



    t_plot64 = cell2mat(calc.dt(m,:,1));
    error_plot64 = cell2mat(calc.error(m,:,1));

    t_plot128 = cell2mat(calc.dt(m,:,2));
    error_plot128 = cell2mat(calc.error(m,:,2));

    nexttile([1,1])
    loglog(t_plot64,error_plot64,LineWidth=3)
    hold on 
    loglog(t_plot128,error_plot128,LineWidth=3,LineStyle="--")
    title(method_names{m},Interpreter="latex")
    xlabel('$\Delta t$',Interpreter='latex')
    ylabel('Error',Interpreter='latex')
    legend('N = 64','N = 128','Location','best')
    grid on
    box on
    fontsize(24,"points")
end

% u_test = Forward_Euler(1.1e-2,tdomain,h(1),X{1},Y{1});
% 
% error_test = Error_Calc(u_test,AN_u_t_end{1})

function u = Forward_Euler(dt, tdomain, h, X, Y)
    tsteps = round((tdomain(2)-tdomain(1))/dt);
    
    u_ti = get_exact_solution(tdomain(1), X, Y); 
    
    for t_i = 2:tsteps-1
        t = (t_i-1)*dt;
        
        % Calculate slope
        slope = compute_rhs(t, u_ti, h, X, Y);
        
        % Step forward & apply new boundaries
        u_next = get_exact_solution(t + dt, X, Y);
        u_next(2:end-1, 2:end-1) = u_ti(2:end-1, 2:end-1) + dt * slope;
        
        u_ti = u_next;
    end
    u = u_ti;
end

function u = Backward_Euler(dt, tdomain, h, X, Y) % Coded Entirely by Google Gemini
    t = tdomain(1); 
    tsteps = round((tdomain(2)-tdomain(1))/dt); 
    
    % Determine the size of the interior grid
    [Ny, Nx] = size(X);
    ny = Ny - 2; % Number of interior points in the Y direction (rows)
    nx = Nx - 2; % Number of interior points in the X direction (columns)
    
    % ---------------------------------------------------------
    % 1. BUILD THE IMPLICIT SPARSE MATRIX (Done ONCE outside loop)
    % ---------------------------------------------------------
    % We use Kronecker tensor products to build the 5-point Laplacian stencil
    Ix = speye(nx);
    Iy = speye(ny);
    ex = ones(nx, 1);
    ey = ones(ny, 1);
    
    % 1D Laplacians for X and Y directions
    Dx = spdiags([ex -2*ex ex], [-1 0 1], nx, nx);
    Dy = spdiags([ey -2*ey ey], [-1 0 1], ny, ny);
    
    % 2D Laplacian Matrix (L)
    L = kron(Ix, Dy) + kron(Dx, Iy);
    
    % Implicit coefficient matrix A: (I - (dt/h^2)*L)
    A = speye(ny * nx) - (dt / h^2) * L;
    
    % ---------------------------------------------------------
    % 2. INITIALIZE 
    % ---------------------------------------------------------
    AN_u_ti = cos(10*t)*sin(X).*sin(Y); 
    u_ti = AN_u_ti; 
    
    % ---------------------------------------------------------
    % 3. TIME STEPPING
    % ---------------------------------------------------------
    for t_i = 2:tsteps-1
        % Backward Euler evaluates the forcing/boundaries at the NEXT time step (t_{n+1})
        t_next = (t_i-1)*dt; 
        
        % Calculate boundaries at t_{n+1}
        AN_u_next = cos(10*t_next)*sin(X).*sin(Y);
        u_next = AN_u_next; % This establishes our boundary conditions
        
        % Forcing function evaluated at t_{n+1}
        fxy_next = (2*cos(10*t_next) - 10*sin(10*t_next)) .* sin(X(2:end-1, 2:end-1)) .* sin(Y(2:end-1, 2:end-1));
        
        % Build the Right Hand Side (RHS) of our equation: u^n + dt*f^{n+1}
        RHS = u_ti(2:end-1, 2:end-1) + dt * fxy_next;
        
        % We must account for the boundary conditions bleeding into the interior
        B_terms = zeros(ny, nx);
        B_terms(1, :) = u_next(1, 2:end-1);       % Top boundary
        B_terms(end, :) = u_next(end, 2:end-1);   % Bottom boundary
        B_terms(:, 1) = u_next(2:end-1, 1);       % Left boundary
        B_terms(:, end) = u_next(2:end-1, end);   % Right boundary
        
        % Add boundary influences to the RHS
        RHS = RHS + (dt / h^2) * B_terms;
        
        % Solve the linear system A * u_{interior}^{n+1} = RHS
        % RHS(:) flattens the 2D matrix into a 1D column vector for the solver
        u_int_next = A \ RHS(:);
        
        % Reshape the 1D solution vector back into the 2D interior grid
        u_next(2:end-1, 2:end-1) = reshape(u_int_next, [ny, nx]);
        
        % Update u_ti for the next iteration
        u_ti = u_next;
    end
    
    u = u_ti;
end

function u = Crank_Nicolson(dt, tdomain, h, X, Y) % Also written entirely by AI
    t = tdomain(1); 
    tsteps = round((tdomain(2)-tdomain(1))/dt); 
    
    % Determine the size of the interior grid
    [Ny, Nx] = size(X);
    ny = Ny - 2; 
    nx = Nx - 2; 
    
    % ---------------------------------------------------------
    % 1. BUILD THE MATRICES (Done ONCE outside loop)
    % ---------------------------------------------------------
    Ix = speye(nx);
    Iy = speye(ny);
    ex = ones(nx, 1);
    ey = ones(ny, 1);
    
    Dx = spdiags([ex -2*ex ex], [-1 0 1], nx, nx);
    Dy = spdiags([ey -2*ey ey], [-1 0 1], ny, ny);
    
    % 2D Laplacian Matrix (L) without the 1/h^2 scaling
    L = kron(Ix, Dy) + kron(Dx, Iy);
    
    % Crank-Nicolson Matrices:
    % Left-Hand Side (Implicit part)
    A = speye(ny * nx) - (dt / (2*h^2)) * L;
    
    % Right-Hand Side (Explicit multiplier part)
    B = speye(ny * nx) + (dt / (2*h^2)) * L;
    
    % ---------------------------------------------------------
    % 2. INITIALIZE 
    % ---------------------------------------------------------
    u_ti = cos(10*t)*sin(X).*sin(Y); 
    
    % ---------------------------------------------------------
    % 3. TIME STEPPING
    % ---------------------------------------------------------
    for t_i = 2:tsteps-1
        t_curr = (t_i-2)*dt; % Current time step (t_n)
        t_next = (t_i-1)*dt; % Next time step (t_{n+1})
        
        % Calculate boundaries at both time steps
        u_curr_bc = cos(10*t_curr)*sin(X).*sin(Y);
        u_next_bc = cos(10*t_next)*sin(X).*sin(Y);
        u_next = u_next_bc; % Establishes our boundary conditions for the future grid
        
        % Forcing function evaluated at both time steps
        fxy_curr = (2*cos(10*t_curr) - 10*sin(10*t_curr)) .* sin(X(2:end-1, 2:end-1)) .* sin(Y(2:end-1, 2:end-1));
        fxy_next = (2*cos(10*t_next) - 10*sin(10*t_next)) .* sin(X(2:end-1, 2:end-1)) .* sin(Y(2:end-1, 2:end-1));
        
        % Average forcing term: (dt / 2) * (f^n + f^{n+1})
        f_avg = (dt / 2) * (fxy_curr + fxy_next);
        
        % Calculate boundary bleeds for both current and next time steps
        B_terms_curr = zeros(ny, nx);
        B_terms_curr(1, :) = u_curr_bc(1, 2:end-1);
        B_terms_curr(end, :) = u_curr_bc(end, 2:end-1);
        B_terms_curr(:, 1) = u_curr_bc(2:end-1, 1);
        B_terms_curr(:, end) = u_curr_bc(2:end-1, end);
        
        B_terms_next = zeros(ny, nx);
        B_terms_next(1, :) = u_next_bc(1, 2:end-1);
        B_terms_next(end, :) = u_next_bc(end, 2:end-1);
        B_terms_next(:, 1) = u_next_bc(2:end-1, 1);
        B_terms_next(:, end) = u_next_bc(2:end-1, end);
        
        % Average boundary bleed term: (dt / 2*h^2) * (B^n + B^{n+1})
        B_total = (dt / (2*h^2)) * (B_terms_curr + B_terms_next);
        
        % Extract current interior 
        u_int_curr = u_ti(2:end-1, 2:end-1);
        
        % Build the Right Hand Side (RHS): B * u^n + f_avg + B_total
        % Note: u_int_curr(:) flattens the matrix into a vector for multiplication
        RHS = B * u_int_curr(:) + f_avg(:) + B_total(:);
        
        % Solve the linear system A * u_{interior}^{n+1} = RHS
        u_int_next = A \ RHS;
        
        % Reshape the 1D solution vector back into the 2D interior grid
        u_next(2:end-1, 2:end-1) = reshape(u_int_next, [ny, nx]);
        
        % Update u_ti for the next iteration
        u_ti = u_next;
    end
    
    u = u_ti;
end

function u = RK2_Midpoint(dt, tdomain, h, X, Y) % Also written by Gemini
    tsteps = round((tdomain(2)-tdomain(1))/dt);
    
    u_ti = get_exact_solution(tdomain(1), X, Y); 
    
    for t_i = 2:tsteps-1
        t = (t_i-1)*dt;
        
        % Stage 1: Half-step prediction
        k1 = compute_rhs(t, u_ti, h, X, Y);
        
        u_half = get_exact_solution(t + dt/2, X, Y);
        u_half(2:end-1, 2:end-1) = u_ti(2:end-1, 2:end-1) + (dt/2) * k1;
        
        % Stage 2: Full step using midpoint slope
        k2 = compute_rhs(t + dt/2, u_half, h, X, Y);
        
        u_next = get_exact_solution(t + dt, X, Y);
        u_next(2:end-1, 2:end-1) = u_ti(2:end-1, 2:end-1) + dt * k2;
        
        u_ti = u_next;
    end
    u = u_ti;
end

function u = BDF2(dt, tdomain, h, X, Y) % Also AI
    t = tdomain(1); 
    tsteps = round((tdomain(2)-tdomain(1))/dt); 
    
    % Determine the size of the interior grid
    [Ny, Nx] = size(X);
    ny = Ny - 2; 
    nx = Nx - 2; 
    
    % ---------------------------------------------------------
    % 1. BUILD THE IMPLICIT SPARSE MATRIX (Done ONCE)
    % ---------------------------------------------------------
    Ix = speye(nx);
    Iy = speye(ny);
    ex = ones(nx, 1);
    ey = ones(ny, 1);
    
    Dx = spdiags([ex -2*ex ex], [-1 0 1], nx, nx);
    Dy = spdiags([ey -2*ey ey], [-1 0 1], ny, ny);
    
    % 2D Laplacian Matrix (L)
    L = kron(Ix, Dy) + kron(Dx, Iy);
    
    % BDF2 Implicit Matrix A: (I - (2*dt)/(3*h^2)*L)
    A = speye(ny * nx) - (2 * dt / (3 * h^2)) * L;
    
    % ---------------------------------------------------------
    % 2. INITIALIZE TWO TIME STEPS (u^{n-1} and u^n)
    % ---------------------------------------------------------
    % Time step 0 (t = 0)
    u_prev = cos(10*t)*sin(X).*sin(Y); 
    
    % Time step 1 (t = dt) -> We use the exact analytical solution to "start" BDF2
    t_1 = t + dt;
    u_curr = cos(10*t_1)*sin(X).*sin(Y); 
    
    % ---------------------------------------------------------
    % 3. TIME STEPPING (Starting at t_2)
    % ---------------------------------------------------------
    % Notice the loop starts at 3 because we already have indices 1 and 2
    for t_i = 3:tsteps-1
        t_next = (t_i-1)*dt; % Evaluating at t_{n+1}
        
        % Calculate boundaries at t_{n+1}
        u_next_bc = cos(10*t_next)*sin(X).*sin(Y);
        u_next = u_next_bc; % Establishes boundaries for the new grid
        
        % Forcing function evaluated at t_{n+1}
        fxy_next = (2*cos(10*t_next) - 10*sin(10*t_next)) .* sin(X(2:end-1, 2:end-1)) .* sin(Y(2:end-1, 2:end-1));
        
        % Build the Right Hand Side (RHS) of the BDF2 equation:
        % RHS = (4/3)*u^n - (1/3)*u^{n-1} + (2/3)*dt*f^{n+1}
        RHS = (4/3) * u_curr(2:end-1, 2:end-1) ...
            - (1/3) * u_prev(2:end-1, 2:end-1) ...
            + (2/3) * dt * fxy_next;
        
        % Boundary Bleed for the implicit Laplacian
        B_terms = zeros(ny, nx);
        B_terms(1, :) = u_next_bc(1, 2:end-1);
        B_terms(end, :) = u_next_bc(end, 2:end-1);
        B_terms(:, 1) = u_next_bc(2:end-1, 1);
        B_terms(:, end) = u_next_bc(2:end-1, end);
        
        % Add boundary influences to RHS (scaled by the BDF2 coefficient 2/3)
        RHS = RHS + (2 * dt / (3 * h^2)) * B_terms;
        
        % Solve the linear system A * u_{interior}^{n+1} = RHS
        u_int_next = A \ RHS(:);
        
        % Reshape the 1D solution vector back into the 2D interior grid
        u_next(2:end-1, 2:end-1) = reshape(u_int_next, [ny, nx]);
        
        % Shift time history backwards for the next loop iteration
        u_prev = u_curr;
        u_curr = u_next;
    end
    
    u = u_curr;
end

function u = RK4(dt, tdomain, h, X, Y)
    tsteps = round((tdomain(2)-tdomain(1))/dt);
    
    u_ti = get_exact_solution(tdomain(1), X, Y); 
    
    for t_i = 2:tsteps-1
        t = (t_i-1)*dt;
        
        % Stage 1
        k1 = compute_rhs(t, u_ti, h, X, Y);
        
        % Stage 2
        u_2 = get_exact_solution(t + dt/2, X, Y);
        u_2(2:end-1, 2:end-1) = u_ti(2:end-1, 2:end-1) + (dt/2) * k1;
        k2 = compute_rhs(t + dt/2, u_2, h, X, Y);
        
        % Stage 3
        u_3 = get_exact_solution(t + dt/2, X, Y);
        u_3(2:end-1, 2:end-1) = u_ti(2:end-1, 2:end-1) + (dt/2) * k2;
        k3 = compute_rhs(t + dt/2, u_3, h, X, Y);
        
        % Stage 4
        u_4 = get_exact_solution(t + dt, X, Y);
        u_4(2:end-1, 2:end-1) = u_ti(2:end-1, 2:end-1) + dt * k3;
        k4 = compute_rhs(t + dt, u_4, h, X, Y);
        
        % Combine
        u_next = get_exact_solution(t + dt, X, Y);
        u_next(2:end-1, 2:end-1) = u_ti(2:end-1, 2:end-1) + (dt/6) * (k1 + 2*k2 + 2*k3 + k4);
        
        u_ti = u_next;
    end
    u = u_ti;
end


function BC = get_exact_solution(t, X, Y)
    % Used to initialize the grid and set boundary conditions at any time 't'
    BC = cos(10*t) * sin(X) .* sin(Y);
end

function du_dt = compute_rhs(t, u, h, X, Y)
    % Returns the time derivative (slope) for the interior points
    
    % 1. Forcing function
    fxy = (2*cos(10*t) - 10*sin(10*t)) .* sin(X(2:end-1, 2:end-1)) .* sin(Y(2:end-1, 2:end-1));
    
    % 2. Spatial Laplacian (5-point stencil)
    num = -4 * u(2:end-1, 2:end-1) ...
           + u(3:end  , 2:end-1) ...
           + u(1:end-2, 2:end-1) ...
           + u(2:end-1, 3:end  ) ...
           + u(2:end-1, 1:end-2);
           
    % 3. Calculate and return the RHS (slope)
    du_dt = num/h^2 + fxy;
end


function u = FD_Method_Result(method,dt,tdomain,h,X,Y)
    switch method
        case 1
            u = Forward_Euler(dt,tdomain,h,X,Y);
        case 2
            u = Backward_Euler(dt,tdomain,h,X,Y);
        case 3
            u = Crank_Nicolson(dt,tdomain,h,X,Y);
        case 4
            u = RK2_Midpoint(dt,tdomain,h,X,Y);
        case 5
            u = BDF2(dt,tdomain,h,X,Y);
        case 6
            u = RK4(dt,tdomain,h,X,Y);
    end
end

function error = Error_Calc(u_num,u_exact)
    error = norm(u_num - u_exact)/norm(u_exact);
end