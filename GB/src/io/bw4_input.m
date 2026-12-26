function p=bw4_input(root,id)
% Only the two permitted response channels and the original rail timing.
file=fullfile(root,'permitted_inputs',id+".mat");
p=load(file,'event','reference_names','contains_protected_target_measurements',...
    'time_s','speed_m_s','entry_s','reference_strain_microstrain');
assert(~p.contains_protected_target_measurements && string(p.event)==id);
assert(isequal(string(p.reference_names(:)),["str_x_BA_uf_031";"str_x_BB_uf_053"]));
assert(isequal(size(p.reference_strain_microstrain),[numel(p.time_s) 2]));
assert(all(isfinite(p.reference_strain_microstrain(:))) && all(diff(p.time_s)>0));
end
