function para = get_para_box50by15(ch, meshnr, with_lake, with_lake_c, h0, S0);
    % input descaled h0 and S0
    % 
    % Note that phi is set to the value satisfying the ellpiptic equation with no storage,
    % which is satisfied in steady state irrespective of e_v
    %
    %
    % with_lake: input into sheet
    % with_lake_c: input into moulin

if with_lake && with_lake_c
    error("Don't input lake into both moulin and sheet")
end

addpath('..')
para = get_default_para();
[pm, pn, pin, ps, pst, psp, mesh, dmesh, pp, pt, psin, pmd, psmd, pcm] = unwrap_all_para(para);
clear para;
rmpath('..')

%% some directories (not added to matlab path
% set all relative to either pm.dir.model_runs or pm.dir.glads
[~, dir_of_this_mfile] = get_mfile_name();
pm.dir.model_runs = dir_of_this_mfile;
pm.dir.data = [pm.dir.model_runs, 'data', '/'];
pm.save_filename_root = '';
% directory to save model output
pm.dir.model_save = 'outputmat/'; % to be set

% mesh file
pm.file.mesh = [pm.dir.data, 'mesh_1/box50by15.mat'];

pm.path.topo_fns = pm.dir.data;
add_paths(pm.path);


% TIME
%%%%%%
if with_lake || with_lake_c
    pt.start = 0;        % start time
    % pt.end   = 300*pp.hour;  % end time
    pt.end   = 300*pp.hour;  % end time
    pt.out_t = pt.start:pp.hour:pt.end;

    % pt.start = pt.out_t(end);        % start time
    % pt.end   = 100*pp.day;  % end time
    % pt.out_t = [pt.out_t, pt.start:1*pp.day:pt.end];
else
    pt.start = 0;        % start time
    pt.end   = 200*pp.day;  % end time
    pt.out_t = pt.start:20*pp.day:pt.end;
end

% MESH
%%%%%%
dmesh = load(pm.file.mesh);
% get desired mesh out (thanks to matlab's syntax this is butt-ugly)
fns = fieldnames(dmesh);
dmesh = getfield(dmesh,fns{1});
dmesh = dmesh{meshnr};

%  PYHSICAL PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%
if ~ch
    pp.l_c = 0;       % width of sheet which contributes to channel melt (m) (edges)
end

pp.g = 9.81;
pp.creep_const_s = 5e-25;
pp.creep_const_c = 5e-25;
pp.e_v = 1e-4;
pp.flags.include_sheet_thickness_in_phi = true;

%  NUMERICAL PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%
steppers = {'fEuler', 'ode113', 'adaptive', 'ode15i', 'ode15s'};
pn.ts.stepper =  steppers{5};

%% BC
% Dirichlet BC for phi: applied at nodes where bmark is odd
pin.bc_dirichlet_phi = make_anon_fn('@(xy, time, bmark, phi_0, phi_m) double(min(phi_m) + 0.*phi_m)');
% Flux BC for phi and h_w: i.e. set phi or h_w such that this flux is
% given. Applied at edges where bmark_edge is even
% zero flux:
% pin.bc_flux = make_anon_fn('@(xy, time, bmark_edge) double(zeros(sum(~logical(mod(bmark_edge,2)) & bmark_edge>0),1))');
% pin.bc_flux = make_anon_fn('@(xy, time, bmark_edge) double(zeros(sum(~logical(mod(bmark_edge,2)) & bmark_edge>0),1) + 1e-3*ones(sum(~logical(mod(bmark_edge,2)) & bmark_edge==4),1))');
pin.bc_flux = make_anon_fn('@(xy, time, bmark_edge) (bmark_edge(~mod(bmark_edge(:), 2) & bmark_edge(:) > 0) == 4) *1e-3');
% f = @(xy, time, bmark_edge) (bmark_edge(~mod(bmark_edge(:), 2) & bmark_edge(:) > 0) == 4) *1e-3

%% IC
if with_lake || with_lake_c
    % initial sheet thickness
    pin.ic_h = make_anon_fn('@(xy, time) double(h0)', h0);
    % initial channel cross sectional area
    pin.ic_S = make_anon_fn('@(xy, time) double(S0)', S0);
else
    % initial sheet thickness
    pin.ic_h = make_anon_fn('@(xy, time) double(0.05 + 0*xy(:,1))');
    % initial channel cross sectional area
    pin.ic_S =  make_anon_fn('@(xy, time) double(0.0 + 0*xy(:,1))');
end

%% Geometry and derived (constant) function
% these are all functions of xy and time only
% pin.bed_elevation = make_anon_fn('@(xy, time) double(xy(:,1)*0)');
% $$$ thick_para = 6;
% $$$ thick_off = 5e3;
% $$$ thick_nz = 1;
%pin.ice_thickness = make_anon_fn('@(xy, time) double(thick_para*sqrt(xy(:,1)+thick_off) - thick_para*sqrt(thick_off) + thick_nz )', thick_para, thick_off, thick_nz );

pin.bed_elevation = make_anon_fn('@(xy, time) double(sqrttopo_bed(xy(:,1), xy(:,2)))' );
pin.ice_thickness = make_anon_fn('@(xy, time) double(sqrttopo_ice(xy(:,1), xy(:,2)))' );

%% Source functions
if with_lake_c
    X = 1e4;              % Center/Start X position of lake input
    Y = 7.5e3;            % Center Y position of lake input
    % find node
    nid = find(all(dmesh.tri.nodes==[X, Y],2));

    n_moulins = 1;
    mo.inds = [nid];
    mo.x_sec_areas = zeros(dmesh.tri.n_nodes,1);  % cross-sectional area of moulin shafts (should make a function of elevation sometime)
    mo.x_sec_areas(nid) = 0; %1e3*5;
    pmd.moulins = mo;
end

% pin.source_term_s = make_anon_fn('@(xy,time) double(input_function(xy,time,with_lake))', with_lake);
node_area = mean(dmesh.tri.area_nodes);
pin.source_term_s = make_anon_fn('@(xy,time) double(input_function(xy,time,with_lake, node_area))', with_lake, node_area);
nodes_ds = dmesh.tri.nodes;
pin.source_term_c = make_anon_fn('@(time) double(input_function_c(time, nodes_ds, with_lake_c))', nodes_ds, with_lake_c);
%

%% Storage term
pin.sigma = make_anon_fn('@(xy, time) double(xy(:,1).*0 + pp.e_v)', pp);  % englacial void ratio

% SCALING PARAMETERS
%%%%%%%%%%%%%%%%%%%%
% now that we have the dmesh we can get the length scale
ps.x = 0.5*(abs(diff(dmesh.x_extent)) + abs(diff(dmesh.y_extent))); % length (m)
ps.x_offset = dmesh.x_extent(1);
ps.y_offset = dmesh.y_extent(1);

% the rest of the scales are calculated:
ps = set_default_scales(ps, pp, dmesh);
% if any scales are to be changed from what set_default_scales sets
% them to do this here:

% SCALE EVERYTHING
%%%%%%%%%%%%%%%%%%
% scaling of the rest
[psp, pst, psmd, psin, mesh] = scale_para(pp, pt, pmd, pin, dmesh, ps);

% END
%%%%%
para = wrap_para(pm, pn, pin, ps, pt, pst, psp, pp, mesh, dmesh, psin, pmd, psmd, pcm);
