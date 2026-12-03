% Suite A

% addpath(fullfile(pwd,'..'))

meshnr = 6;

channels = true;

% Make steady state for initial condition
para = get_para_box50by15(channels, meshnr, false, false, []);
steady_out = run_model(para);
%% unwrap the model output structure:
[para, fields, phis, h_sheets, S_channels, u_beds] = unwrap_model_output_unc(steady_out);
[pm, pn, pin, ps, pst, psp, mesh, dmesh, pp, pt, psin, pmd, psmd] = unwrap_all_para(para);
N_eff = pp_get_N(phis, fields.nodes.phi_0, para.mesh)*para.scale.phi/1e6;
% ah
% aNnc
save_model_run(steady_out, ['glads2comp_steady_mesh',num2str(meshnr),'.mat']);
glads_save_as_mat(steady_out, ['outputmat/glads2comp_steady_mesh',num2str(meshnr),'.mat'], 500, 1:size(N_eff,2), true);

% run lake drainage with input into sheet
para = get_para_box50by15(channels, meshnr, true, false, steady_out.h_sheets(:,end)*para.scale.h, steady_out.S_channels(:,end)*para.scale.S);
it_drained = find(para.time.out_t > 1.4*3600);
it_drained = it_drained(1);
lake_out = run_model(para);
%% unwrap the model output structure:
[para, fields, phis, h_sheets, S_channels, u_beds] = unwrap_model_output_unc(lake_out);
[pm, pn, pin, ps, pst, psp, mesh, dmesh, pp, pt, psin, pmd, psmd] = unwrap_all_para(para);
N_eff = pp_get_N(phis, fields.nodes.phi_0, para.mesh)*para.scale.phi/1e6;
sum((h_sheets(:,it_drained) - steady_out.h_sheets(:,end)).*para.scale.h.*dmesh.tri.area_nodes)
sum((h_sheets(:,end) - steady_out.h_sheets(:,end)).*para.scale.h.*dmesh.tri.area_nodes)
% adnc
% ah
% aNnc
save_model_run(lake_out, ['glads2comp_l_mesh',num2str(meshnr),'.mat']);
glads_save_as_mat(lake_out, ['outputmat/glads2comp_l_mesh',num2str(meshnr),'.mat'], 500, 1:size(N_eff,2), true);

% % run lake drainage with input into moulin (not used in paper)
% para = get_para_box50by15(channels, meshnr, false, true, steady_out.h_sheets(:,end)*para.scale.h, steady_out.S_channels(:,end)*para.scale.S);
% lake_m_out = run_model(para);
% %% unwrap the model output structure:
% [para, fields, phis, h_sheets, S_channels, u_beds] = unwrap_model_output_unc(lake_m_out);
% [pm, pn, pin, ps, pst, psp, mesh, dmesh, pp, pt, psin, pmd, psmd] = unwrap_all_para(para);
% N_eff = pp_get_N(phis, fields.nodes.phi_0, para.mesh)*para.scale.phi/1e6;
% sum((h_sheets(:,it_drained) - steady_out.h_sheets(:,end))*para.scale.h.*dmesh.tri.area_nodes)
% sum((h_sheets(:,end) - steady_out.h_sheets(:,end))*para.scale.h.*dmesh.tri.area_nodes)
% % adnc
% % ah
% % aNnc
% save_model_run(lake_m_out, ['glads2comp-moulin_l_mesh',num2str(meshnr),'.mat']);
% glads_save_as_mat(lake_m_out, ['outputmat/glads2comp-moulin_l_mesh',num2str(meshnr),'.mat'], 500, 1:size(N_eff,2), true);
