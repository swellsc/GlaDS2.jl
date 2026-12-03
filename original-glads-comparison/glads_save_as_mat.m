function glads_save_as_mat(os, filename, dx, timeinds, force)
% glads_save_as_mat(os, filename, dx, timeinds, force)
%
% Interpolate GlaDS unstructured-mesh outputs onto a regular structured
% grid and save as a .mat file.
%
% Inputs:
%   os        -- GlaDS output structure
%   filename  -- output .mat file path
%   dx        -- grid resolution [m]
%   timeinds  -- time indices to save (default: all; 'end': last only)
%   force     -- if true, overwrite existing file (default: false)
%
% The structured grid covers x in [0, lx] and y in [0, ly] with spacing dx.
% Grid points outside the unstructured mesh return NaN.
%
% Node-based variables (on the regular grid x, y):
%   x        [1 x nx]        grid x-axis (m)
%   y        [1 x ny]        grid y-axis (m)
%   time     [1 x nt]        time vector (s), relative to first output time
%   dx                       grid resolution used (m)
%   h_sheet  [ny x nx x nt]  water sheet thickness (m)
%   phi      [ny x nx x nt]  hydraulic potential (Pa)
%   N        [ny x nx x nt]  effective pressure (Pa)
%   p_w      [ny x nx x nt]  water pressure (Pa)
%
% Staggered C-grid face variables:
%   xs       [1 x (nx-1)]          staggered x-axis, x-faces (m)
%   ys       [1 x (ny-1)]          staggered y-axis, y-faces (m)
%   Sx       [ny x (nx-1) x nt]    channel cross-section, x-oriented edges (m^2)
%   Sy       [(ny-1) x nx x nt]    channel cross-section, y-oriented edges (m^2)
%   Qx       [ny x (nx-1) x nt]    channel discharge,     x-oriented edges (m^3/s)
%   Qy       [(ny-1) x nx x nt]    channel discharge,     y-oriented edges (m^3/s)
%   qx       [ny x (nx-1) x nt]    sheet discharge x-component, x-faces (m^2/s)
%   qy       [(ny-1) x nx x nt]    sheet discharge y-component, y-faces (m^2/s)
%
% Channel edges (S, Q) are assigned to faces by dominant orientation:
%   |dx_edge| >= |dy_edge|  ->  x-face (xs_i, y_j)
%   |dy_edge| >  |dx_edge|  ->  y-face (x_i, ys_j)
% Sheet discharge (q) components are assigned directly: qx -> x-faces, qy -> y-faces,
% using the element centroid as the source location.
% When multiple elements/edges map to the same face their values are summed.
% Faces with no contributing elements/edges are 0.

if ~exist('force', 'var') || isempty(force)
    force = false;
end
if force
    if exist(filename, 'file')
        delete(filename)
    end
end

if ~exist('timeinds', 'var') || isempty(timeinds)
    timeinds = 1:size(os.h_sheets, 2);
elseif strcmp(timeinds, 'end')
    timeinds = size(os.h_sheets, 2);
end

para = os.para;
ps   = para.scale;
pp   = para.physical;
tri  = para.dmesh.tri;
nt   = length(timeinds);
time = para.time.out_t(timeinds) - para.time.out_t(timeinds(1));

%% Unscaled physical variables on nodes
h_sheet_raw = os.h_sheets(:, timeinds) * ps.h;
phi_raw     = os.phis(:, timeinds)     * ps.phi;
p_w_raw     = bsxfun(@minus, phi_raw, os.fields.nodes.phi_m * ps.phi);

N_eff   = pp_get_N(os.phis, os.fields.nodes.phi_0, tri) * ps.phi;
N_raw   = N_eff(:, timeinds);

% variables on elements
cell_midpoints = 1/3*(tri.nodes(tri.connect(:,1),:) + tri.nodes(tri.connect(:,2),:) + tri.nodes(tri.connect(:,3),:));
[dis, ~, ~, ~, ~] = pp_discharge_element(os.h_sheets, os.phis, os.para.mesh.tri, os.para.scaled_phys);
% dis: [n_elements x 2 x n_all_times], components (x, y); select timeinds and scale
q_raw = dis(:, :, timeinds) * ps.q;   % [n_elements x 2 x nt], units m^2/s

%% Unscaled physical variables on edges
S_raw = os.S_channels(:, timeinds) * ps.S;   % [n_edges x nt]

[Q_raw_all, ~] = pp_discharge_edge_scaled(os.S_channels, os.phis, ...
                     os.para.mesh.tri, os.para.scaled_phys);
Q_raw = Q_raw_all(:, timeinds) * ps.Q;       % [n_edges x nt]

%% Output structured grid
lx = 50 * 1e3;
ly = 15 * 1e3;
x  = 0:dx:lx;
y  = 0:dx:ly;
nx = length(x);
ny = length(y);

% Staggered axes (face centres)
xs = x(1:end-1) + dx/2;   % [1 x (nx-1)], x-face x-coords
ys = y(1:end-1) + dx/2;   % [1 x (ny-1)], y-face y-coords

[X, Y] = meshgrid(x, y);   % [ny x nx]

%% Interpolate node-based variables onto structured grid
% scatteredInterpolant with 'natural' neighbour interpolation;
% ExtrapolationMethod 'none' returns NaN for points outside the convex hull.
node_x = tri.nodes(:, 1);
node_y = tri.nodes(:, 2);

h_sheet = nan(ny, nx, nt);
phi     = nan(ny, nx, nt);
N       = nan(ny, nx, nt);
p_w     = nan(ny, nx, nt);

for t = 1:nt
    F_h   = scatteredInterpolant(node_x, node_y, h_sheet_raw(:, t), 'natural', 'none');
    F_phi = scatteredInterpolant(node_x, node_y, phi_raw(:, t),     'natural', 'none');
    F_N   = scatteredInterpolant(node_x, node_y, N_raw(:, t),       'natural', 'none');
    F_pw  = scatteredInterpolant(node_x, node_y, p_w_raw(:, t),     'linear', 'none');

    h_sheet(:, :, t) = reshape(F_h(X(:),   Y(:)),   ny, nx);
    phi(:, :, t)     = reshape(F_phi(X(:), Y(:)),   ny, nx);
    N(:, :, t)       = reshape(F_N(X(:),   Y(:)),   ny, nx);
    p_w(:, :, t)     = reshape(F_pw(X(:),  Y(:)),   ny, nx);
end

%% Assign edge-based channel variables onto staggered C-grid
%
% Each unstructured edge is classified by its dominant orientation:
%   |dx_edge| >= |dy_edge|  ->  x-oriented, assigned to x-face grid (xs, y)
%   |dy_edge| >  |dx_edge|  ->  y-oriented, assigned to y-face grid (x, ys)
%
% The edge midpoint is snapped to the nearest staggered face centre.
% Values from multiple edges mapping to the same face are summed.
% Faces with no contributing edges remain NaN.

% Edge geometry
xy1 = tri.nodes(tri.connect_edge(:, 1), :);   % [n_edges x 2]
xy2 = tri.nodes(tri.connect_edge(:, 2), :);   % [n_edges x 2]
edge_dx  = xy2(:, 1) - xy1(:, 1);             % [n_edges x 1]
edge_dy  = xy2(:, 2) - xy1(:, 2);             % [n_edges x 1]
mid_x    = (xy1(:, 1) + xy2(:, 1)) / 2;       % edge midpoint x
mid_y    = (xy1(:, 2) + xy2(:, 2)) / 2;       % edge midpoint y

is_x_edge = abs(edge_dx) >= abs(edge_dy);     % true -> x-oriented edge

% Preallocate accumulator and hit-count arrays (NaN where never written)
Sx_acc = zeros(ny, nx-1, nt);   Sx_hit = false(ny, nx-1);
Sy_acc = zeros(ny-1, nx, nt);   Sy_hit = false(ny-1, nx);
Qx_acc = zeros(ny, nx-1, nt);
Qy_acc = zeros(ny-1, nx, nt);

% --- x-oriented edges -> x-faces at (xs_i, y_j) ---
idx_x = find(is_x_edge);
if ~isempty(idx_x)
    % Nearest index into xs (1..nx-1) and y (1..ny)
    ci = round((mid_x(idx_x) - xs(1)) / dx) + 1;   % col index in xs
    ri = round((mid_y(idx_x) - y(1))  / dx) + 1;   % row index in y

    % Keep only indices that fall within the grid
    valid = ci >= 1 & ci <= nx-1 & ri >= 1 & ri <= ny;
    idx_x  = idx_x(valid);
    ci = ci(valid);
    ri = ri(valid);

    for k = 1:length(idx_x)
        e = idx_x(k);
        Sx_acc(ri(k), ci(k), :) = Sx_acc(ri(k), ci(k), :) + reshape(S_raw(e, :), 1, 1, nt);
        Qx_acc(ri(k), ci(k), :) = Qx_acc(ri(k), ci(k), :) + reshape(Q_raw(e, :), 1, 1, nt);
        Sx_hit(ri(k), ci(k))    = true;
    end
end

% --- y-oriented edges -> y-faces at (x_i, ys_j) ---
idx_y = find(~is_x_edge);
if ~isempty(idx_y)
    ci = round((mid_x(idx_y) - x(1))  / dx) + 1;   % col index in x
    ri = round((mid_y(idx_y) - ys(1)) / dx) + 1;   % row index in ys

    valid = ci >= 1 & ci <= nx & ri >= 1 & ri <= ny-1;
    idx_y  = idx_y(valid);
    ci = ci(valid);
    ri = ri(valid);

    for k = 1:length(idx_y)
        e = idx_y(k);
        Sy_acc(ri(k), ci(k), :) = Sy_acc(ri(k), ci(k), :) + reshape(S_raw(e, :), 1, 1, nt);
        Qy_acc(ri(k), ci(k), :) = Qy_acc(ri(k), ci(k), :) + reshape(Q_raw(e, :), 1, 1, nt);
        Sy_hit(ri(k), ci(k))    = true;
    end
end

% Apply NaN mask to faces that received no edges
Sx = Sx_acc;   Sx(repmat(~Sx_hit, 1, 1, nt)) = 0;
Sy = Sy_acc;   Sy(repmat(~Sy_hit, 1, 1, nt)) = 0;
Qx = Qx_acc;   Qx(repmat(~Sx_hit, 1, 1, nt)) = 0;
Qy = Qy_acc;   Qy(repmat(~Sy_hit, 1, 1, nt)) = 0;

%% Assign element-based sheet discharge components onto staggered C-grid
%
% pp_discharge_element returns a 2-component (x, y) discharge vector per element.
% The x-component is assigned to the nearest x-face (xs_i, y_j) using the
% element centroid; the y-component to the nearest y-face (x_i, ys_j).
% Multiple elements mapping to the same face are summed.
% Faces with no contributing elements are NaN.

el_x = cell_midpoints(:, 1);   % [n_elements x 1]
el_y = cell_midpoints(:, 2);   % [n_elements x 1]
n_el = size(cell_midpoints, 1);

qx_acc = zeros(ny, nx-1, nt);   qx_hit = false(ny, nx-1);
qy_acc = zeros(ny-1, nx, nt);   qy_hit = false(ny-1, nx);

% x-component -> x-faces (xs_i, y_j)
ci_el = round((el_x - xs(1)) / dx) + 1;   % col index in xs
ri_el = round((el_y - y(1))  / dx) + 1;   % row index in y
valid_x = ci_el >= 1 & ci_el <= nx-1 & ri_el >= 1 & ri_el <= ny;

for k = 1:n_el
    if valid_x(k)
        qx_acc(ri_el(k), ci_el(k), :) = qx_acc(ri_el(k), ci_el(k), :) ...
            + reshape(q_raw(k, 1, :), 1, 1, nt);
        qx_hit(ri_el(k), ci_el(k)) = true;
    end
end

% y-component -> y-faces (x_i, ys_j)
ci_el = round((el_x - x(1))  / dx) + 1;   % col index in x
ri_el = round((el_y - ys(1)) / dx) + 1;   % row index in ys
valid_y = ci_el >= 1 & ci_el <= nx & ri_el >= 1 & ri_el <= ny-1;

for k = 1:n_el
    if valid_y(k)
        qy_acc(ri_el(k), ci_el(k), :) = qy_acc(ri_el(k), ci_el(k), :) ...
            + reshape(q_raw(k, 2, :), 1, 1, nt);
        qy_hit(ri_el(k), ci_el(k)) = true;
    end
end

% Apply NaN mask
qx = qx_acc;   qx(repmat(~qx_hit, 1, 1, nt)) = NaN;
qy = qy_acc;   qy(repmat(~qy_hit, 1, 1, nt)) = NaN;

%% Save to .mat file
save(filename, 'x', 'y', 'xs', 'ys', 'time', 'dx', ...
     'h_sheet', 'phi', 'N', 'p_w', ...
     'Sx', 'Sy', 'Qx', 'Qy', ...
     'qx', 'qy');

end
