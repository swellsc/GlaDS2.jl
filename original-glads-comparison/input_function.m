function m = input_function(xy, time, with_lake, node_area)
  % sheet input
  %
  % if with_lake is set, then lake is input into sheet.

day = 24*3600;
m   =  0*xy(:,1) + 0.01/day * 0.1;
% m   =  0*xy(:,1) + 0.01/day * 2; % *2 get channels to about the lake

if with_lake
    % 1. Define Lake Parameters

    V = 44e6;             % Supraglacial lake volume (m^3)
    T = 1.4 * 3600;       % Total drainage time (seconds)
    % 5x5km is about what glads-2 make the blister
    LX = .5e3;              % x-length of lake input area (meters)
    LY = .5e3;              % y-length of lake input area (meters)
    X = 1e4;              % Center/Start X position of lake input
    Y = 7.5e3;            % Center Y position of lake input
    t_start = 0;          % Drainage start time
    
    % Separate unstructured coordinates
    xc = xy(:, 1);
    yc = xy(:, 2);

    % 2. Find nodes falling within the bounding box
    lake_idx = (xc > (X-LX/2)) & (xc < (X + LX/2)) & (yc > (Y - LY/2)) & (yc < (Y + LY/2));
    n_lake = sum(lake_idx);

    % 3. Fallback: If the mesh is too coarse and no nodes are inside the box,
    % error
    if ~any(lake_idx)
      error("No nodes at lake")
    end
    
    % 4. Calculate Hydrograph Discharge Q (m^3/s)
    t_rel = time - t_start;
    Q = max(0, (6 * V / T^3) * t_rel * (T - t_rel));
   
    % 5. Unstructured Area Normalization
    m(lake_idx) = m(lake_idx) + Q/n_lake/node_area;
end

%% Original lake input function of sandra
% @views function lake_drain(t, xc, yc, dx, dy)
%     V = 44e6             # supraglacial lake volume
%     T = 1.4 * 3600        # total drainage time
%     LX = 10            # x-length of lake input area
%     LY = 10             # y-length of lake input area
%     X = 1e4          # center position of lake input
%     Y = 7.5e3

%     lake_drain = zeros(length(xc), length(yc))
%     lake_idx = zeros(length(xc), length(yc))
%     pt_drainage = 0
%     lake_idx = (X .< xc) .& (xc .< (X + LX)) .& ((Y - LY/2) .< yc') .& (yc' .< (Y + LY/2))
%     if all(iszero, lake_idx)
%         lake_idx[argmin(abs.(X .- xc)), argmin(abs.(Y .- yc))] = true
%     end
%     t_start = 0 

%     if t > t_start
%         pt_drainage = max(0, 6V / T^3 * (t-t_start) * (T - (t-t_start)) / (LX*LY))
%         @. lake_drain[lake_idx] = pt_drainage
%     end
%     A_cells = sum(lake_idx) * dx * dy   # area taken up by cells in lake_idx

%     return lake_drain * LX*LY / A_cells
% end
  
